import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT / "harness") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "harness"))

from verify_public_data import (  # noqa: E402
    detect_compat_target,
    detect_hotspot,
    detect_learned_ob,
    detect_methylation,
    detect_noise_mode,
    detect_ob_mode,
)


def _resolve_vardictjava_data_root() -> pathlib.Path:
    if (REPO_ROOT / "VarDictJava" / "src" / "test" / "resources").is_dir():
        droot = REPO_ROOT
    else:
        droot = REPO_ROOT
        try:
            common = subprocess.check_output(
                ["git", "-C", str(REPO_ROOT), "rev-parse", "--git-common-dir"],
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
            if common:
                cand = (REPO_ROOT / common).resolve().parent
                if (cand / "VarDictJava" / "src" / "test" / "resources").is_dir():
                    droot = cand
        except Exception:
            pass
    hg19_fa = droot / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
    if not hg19_fa.is_file() or not (droot / "VarDictJava" / "testdata" / "fastas" / "hg19.fa.fai").is_file():
        subprocess.run(
            [sys.executable, str(REPO_ROOT / "harness" / "convert_fastas.py"), "--data-root", str(droot)],
            cwd=str(droot),
            check=True,
        )
    return droot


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
        # Real-data provenance (AGENTS.md §0c): git-tracked COLO829 paired-end sequencing alignments
        # (Colo829-18_S3-sort.bam tumor & Colo829-19_S4-sort.bam normal on hg19.fa + harness/slices/s3.bed
        # chr1:755917-756517 SAMD11 exon) so genuine F1R2/F2R1 read pairs are non-vacuously exercised.
        vdr = self._resolve_vdr_bin()
        droot = _resolve_vardictjava_data_root()
        ref = str(droot / "VarDictJava" / "testdata" / "fastas" / "hg19.fa")
        vj_bams = droot / "VarDictJava" / "src" / "test" / "resources" / "com" / "astrazeneca" / "vardict" / "integrationtests"
        tumor_bam = str(vj_bams / "Colo829-18_S3-sort.bam")
        normal_bam = str(vj_bams / "Colo829-19_S4-sort.bam")
        bed = str(REPO_ROOT / "harness" / "slices" / "s3.bed")

        def run_vcf(extra_args, bam_arg=tumor_bam):
            out = subprocess.check_output(
                [
                    vdr, "-G", ref, "-b", bam_arg,
                    "-N", ("T|N" if "|" in bam_arg else "COLO829"),
                    "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z",
                    *extra_args, bed,
                ],
                text=True,
            )
            lines = out.splitlines()
            hdrs = [ln for ln in lines if ln.startswith("#")]
            recs = [ln.split("\t") for ln in lines if ln and not ln.startswith("#")]
            return hdrs, recs

        def assert_nonzero_f1r2_f2r1(recs, is_paired=False):
            self.assertGreater(len(recs), 0, "expected non-empty VCF calls on real COLO829 exon slice")
            total_oriented = 0
            for cols in recs:
                fmt_keys = cols[8].split(":")
                self.assertIn("F1R2", fmt_keys)
                self.assertIn("F2R1", fmt_keys)
                f1_idx = fmt_keys.index("F1R2")
                f2_idx = fmt_keys.index("F2R1")
                sample_cols = (cols[9], cols[10]) if is_paired else (cols[9],)
                for scol in sample_cols:
                    svals = scol.split(":")
                    f1 = [int(x) for x in svals[f1_idx].split(",")]
                    f2 = [int(x) for x in svals[f2_idx].split(",")]
                    self.assertEqual(len(f1), 2)
                    self.assertEqual(len(f2), 2)
                    total_oriented += sum(f1) + sum(f2)
            self.assertGreater(total_oriented, 20, "expected real F1R2/F2R1 pair counts > 20")

        # 1. Default --orientation-bias emits OBP, SOB, F1R2, F2R1, and OrientationBias (0.10:0.80:0.01)
        ob_hdrs, ob_recs = run_vcf(["--orientation-bias"])
        assert_nonzero_f1r2_f2r1(ob_recs)
        self.assertTrue(any(h.startswith("##INFO=<ID=OBP,Number=1,Type=Float,") for h in ob_hdrs))
        self.assertTrue(any(h.startswith("##INFO=<ID=SOB,Number=1,Type=Float,") for h in ob_hdrs))
        self.assertTrue(any(h.startswith("##FORMAT=<ID=F1R2,Number=R,Type=Integer,") for h in ob_hdrs))
        self.assertTrue(any(h.startswith("##FORMAT=<ID=F2R1,Number=R,Type=Integer,") for h in ob_hdrs))
        self.assertIn(
            '##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.10, SOB >= 0.80, OBP < 0.01)">',
            ob_hdrs,
        )
        self.assertFalse(any(h.startswith("##VarDictRustUmi") for h in ob_hdrs))

        # 2. Custom thresholds --orientation-bias=0.25:0.75:0.05 format dynamically & fire on real COLO829 chr1:755940 C>T (AF=0.2308, SOB=1, OBP=0.01399)
        custom_hdrs, custom_recs = run_vcf(["--orientation-bias=0.25:0.75:0.05"])
        assert_nonzero_f1r2_f2r1(custom_recs)
        self.assertIn(
            '##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.25, SOB >= 0.75, OBP < 0.05)">',
            custom_hdrs,
        )
        self.assertTrue(
            any("OrientationBias" in c[6].split(";") for c in custom_recs),
            f"expected >= 1 real COLO829 record flagged OrientationBias under 0.25:0.75:0.05: {[c[:7] for c in custom_recs]}",
        )

        # 3. --orientation-bias=annotate (single & paired) emits OBP/SOB/F1R2/F2R1 and omits ##FILTER=<ID=OrientationBias,...>
        for bam_spec, extra in ((tumor_bam, []), (f"{tumor_bam}|{normal_bam}", ["--fisher"])):
            ann_hdrs, ann_recs = run_vcf(["--orientation-bias=annotate", *extra], bam_arg=bam_spec)
            assert_nonzero_f1r2_f2r1(ann_recs, is_paired=("|" in bam_spec))
            self.assertTrue(any(h.startswith("##INFO=<ID=OBP,") for h in ann_hdrs))
            self.assertTrue(any(h.startswith("##INFO=<ID=SOB,") for h in ann_hdrs))
            self.assertTrue(any(h.startswith("##FORMAT=<ID=F1R2,Number=R,") for h in ann_hdrs))
            self.assertTrue(any(h.startswith("##FORMAT=<ID=F2R1,Number=R,") for h in ann_hdrs))
            self.assertFalse(
                any(h.startswith("##FILTER=<ID=OrientationBias") for h in ann_hdrs),
                f"annotate mode must omit ##FILTER=<ID=OrientationBias,...>: {ann_hdrs}",
            )
            self.assertFalse(any("OrientationBias" in c[6].split(";") for c in ann_recs))
            self.assertFalse(any(h.startswith("##VarDictRustUmi") for h in ann_hdrs))

        # 4. --preset hifi, --preset ont, --preset ultima, and --preset ctdna stamp ##VarDictRustCompat=off & ##VarDictRustPreset=<p>,
        # omit static ##FILTER=<ID=NM...> on hifi/ont unless --vcf-max-nm is passed, and emit zero ##VarDictRustUmi
        for preset in ("hifi", "ont", "ultima", "ctdna"):
            p_hdrs, p_recs = run_vcf(["--preset", preset, "--orientation-bias"])
            assert_nonzero_f1r2_f2r1(p_recs)
            self.assertIn("##VarDictRustCompat=off", p_hdrs)
            self.assertIn(f"##VarDictRustPreset={preset}", p_hdrs)
            self.assertFalse(any(h.startswith("##VarDictRustUmi") for h in p_hdrs))
            if preset in ("hifi", "ont"):
                self.assertFalse(
                    any(h.startswith("##FILTER=<ID=NM") for h in p_hdrs),
                    f"--preset {preset} must omit static ##FILTER=<ID=NM...> when --vcf-max-nm is unset: {p_hdrs}",
                )
                self.assertTrue(any(h.startswith("##INFO=<ID=ERRP,") for h in p_hdrs))
                self.assertTrue(any(h.startswith("##FILTER=<ID=PolymerNoise,") for h in p_hdrs))
            elif preset == "ultima":
                self.assertTrue(any(h.startswith("##FILTER=<ID=NM5.25,") for h in p_hdrs))
                self.assertTrue(any(h.startswith("##INFO=<ID=ERRP,") for h in p_hdrs))
                self.assertTrue(any(h.startswith("##FILTER=<ID=PolymerNoise,") for h in p_hdrs))
            else:
                self.assertTrue(any(h.startswith("##FILTER=<ID=NM5.25,") for h in p_hdrs))
                self.assertFalse(any(h.startswith("##INFO=<ID=ERRP,") for h in p_hdrs))
                self.assertFalse(any(h.startswith("##FILTER=<ID=PolymerNoise,") for h in p_hdrs))

        hifi_nm_hdrs, _ = run_vcf(["--preset", "hifi", "--vcf-max-nm", "40", "--orientation-bias"])
        self.assertIn('##FILTER=<ID=NM40,Description="Mean mismatches in reads >= 40, thus likely false positive">', hifi_nm_hdrs)

        # 5. --noise-model[=MAX_ERRP|annotate|off] and --methylation headers (single & paired)
        nm_ann_hdrs, nm_ann_recs = run_vcf(["--preset", "hifi", "--noise-model=annotate"])
        self.assertTrue(any(h.startswith("##INFO=<ID=ERRP,") for h in nm_ann_hdrs))
        self.assertFalse(any(h.startswith("##FILTER=<ID=PolymerNoise,") for h in nm_ann_hdrs))
        self.assertTrue(all(";ERRP=" in c[7] and "PolymerNoise" not in c[6].split(";") for c in nm_ann_recs))

        nm_off_hdrs, nm_off_recs = run_vcf(["--preset", "hifi", "--noise-model=off"])
        self.assertFalse(any(h.startswith("##INFO=<ID=ERRP,") for h in nm_off_hdrs))
        self.assertFalse(any(h.startswith("##FILTER=<ID=PolymerNoise,") for h in nm_off_hdrs))
        self.assertTrue(all(";ERRP=" not in c[7] for c in nm_off_recs))

        meth_hdrs, meth_recs = run_vcf(["--compat=off", "--noise-model=0.01", "--methylation"], bam_arg=f"{tumor_bam}|{normal_bam}")
        self.assertTrue(any(h.startswith("##INFO=<ID=DMETH,Number=1,Type=Float,") for h in meth_hdrs))
        self.assertTrue(any(h.startswith("##FORMAT=<ID=METH,Number=R,Type=Float,") for h in meth_hdrs))
        self.assertIn(
            '##FILTER=<ID=PolymerNoise,Description="Repeat-unit polymer stutter artifact (ERRP >= 0.01)">',
            meth_hdrs,
        )
        self.assertTrue(all("METH" in c[8].split(":") and ";ERRP=" in c[7] for c in meth_recs))

        # 6. PR 3: --compat=v1.1|v1.2 headers, --preset wes default Learned NetAsym12 + =learn:0.02 + =off, and --hotspot INFO/HOTSPOT
        v11_hdrs, _ = run_vcf(["--compat=v1.1"])
        self.assertIn("##VarDictRustCompat=v1.1", v11_hdrs[:5])
        self.assertNotIn("##VarDictRustCompat=off", v11_hdrs)

        v12_hdrs, _ = run_vcf(["--preset", "wes", "--compat=v1.2", "--orientation-bias=learn:0.02"])
        self.assertEqual(v12_hdrs[2], "##VarDictRustCompat=v1.2")
        self.assertEqual(v12_hdrs[3], "##VarDictRustPreset=wes")
        self.assertTrue(
            v12_hdrs[4].startswith("##VarDictRustOrientationPrior=model=NetAsym12;iters="),
            f"expected ##VarDictRustOrientationPrior immediately after ##VarDictRustPreset=wes: {v12_hdrs[:6]}",
        )
        self.assertIn(
            '##FILTER=<ID=OrientationBias,Description="Sample-adaptive NetAsym 12-channel MAP EM read-pair orientation artifact (OBP < 0.02)">',
            v12_hdrs,
        )

        v13_hdrs, _ = run_vcf(["--preset", "wes", "--compat=v1.3", "--orientation-bias=learn:0.02"])
        self.assertEqual(v13_hdrs[2], "##VarDictRustCompat=v1.3")
        self.assertEqual(v13_hdrs[3], "##VarDictRustPreset=wes")

        wes_off_hdrs, _ = run_vcf(["--preset", "wes", "--orientation-bias=off"])
        self.assertFalse(any(h.startswith("##VarDictRustOrientationPrior=") for h in wes_off_hdrs))
        self.assertFalse(any(h.startswith("##INFO=<ID=OBP,") for h in wes_off_hdrs))
        self.assertFalse(any(h.startswith("##FILTER=<ID=OrientationBias,") for h in wes_off_hdrs))

        with tempfile.NamedTemporaryFile("w", suffix=".vcf", encoding="utf-8", delete=False) as tf_hs:
            tf_hs.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t755940\t.\tC\tT\t.\t.\t.\n")
            hs_path = tf_hs.name
        try:
            hs_hdrs, hs_recs = run_vcf(["--compat=off", f"--hotspot={hs_path}"])
            self.assertIn(
                '##INFO=<ID=HOTSPOT,Number=0,Type=Flag,Description="Variant matches curated somatic hotspot allele">',
                hs_hdrs,
            )
            self.assertTrue(
                any(c[1] == "755940" and ";HOTSPOT" in c[7] for c in hs_recs),
                f"expected HOTSPOT flag on COLO829 chr1:755940 C>T: {[c[:8] for c in hs_recs]}",
            )
        finally:
            if os.path.exists(hs_path):
                os.remove(hs_path)

    def test_sv_mode_header_metadata_ordering_and_absence(self):
        # Real-data provenance: git-tracked L861Q.bam (EGFR L861Q chr7:55259400-55259600),
        # HCC2218_BL_realigins.bam|HCC2218_C_realigins.bam (chrX:7811670-7811868), and
        # beds/correct_8columns_amplicon.bed on hg19.fa.
        vdr = self._resolve_vdr_bin()
        droot = _resolve_vardictjava_data_root()
        ref = str(droot / "VarDictJava" / "testdata" / "fastas" / "hg19.fa")
        vj_bams = (
            droot
            / "VarDictJava"
            / "src"
            / "test"
            / "resources"
            / "com"
            / "astrazeneca"
            / "vardict"
            / "integrationtests"
        )
        single_bam = str(vj_bams / "L861Q.bam")
        paired_bam = f"{vj_bams / 'HCC2218_BL_realigins.bam'}|{vj_bams / 'HCC2218_C_realigins.bam'}"
        amp_bed = str(vj_bams / "beds" / "correct_8columns_amplicon.bed")

        def run_cmd(extra_args, bam_arg=single_bam, region_or_bed=("-R", "chr7:55259400-55259600")):
            return subprocess.run(
                [
                    vdr,
                    "-G",
                    ref,
                    "-b",
                    bam_arg,
                    "-N",
                    ("HCC2218_BL|HCC2218_C" if "|" in bam_arg else "L861Q"),
                    "--threads=1",
                    *extra_args,
                    *region_or_bed,
                ],
                capture_output=True,
                text=True,
            )

        bnd_info_headers = (
            '##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">',
            '##INFO=<ID=EVENT,Number=1,Type=String,Description="ID of event associated to breakend">',
            '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">',
            '##INFO=<ID=OFFTARGET_MATE,Number=0,Type=Flag,Description="Mate breakend lies outside target BED regions">',
        )
        svtype_non_graph = '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type: INV DUP DEL INS FUS">'
        svtype_graph = '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type: INV DUP DEL INS FUS BND">'

        # 1. Legacy (no --sv) and --sv=off MUST exit 0 and NEVER emit ##VarDictRustSv or BND INFO headers
        for extra in (
            [],
            ["--compat=off"],
            ["--sv=off"],
            ["--compat=off", "--sv=off"],
            ["--preset", "wes"],
            ["--preset", "wes", "--sv=off"],
        ):
            proc = run_cmd(extra)
            self.assertEqual(
                proc.returncode,
                0,
                f"Expected exit 0 for {extra!r}, stderr={proc.stderr}",
            )
            hdrs = [ln for ln in proc.stdout.splitlines() if ln.startswith("#")]
            self.assertFalse(
                any(h.startswith("##VarDictRustSv") for h in hdrs),
                f"Expected no ##VarDictRustSv header for {extra!r}, got {hdrs[:8]}",
            )
            self.assertIn(svtype_non_graph, hdrs)
            self.assertNotIn(svtype_graph, hdrs)
            for bh in bnd_info_headers:
                self.assertNotIn(bh, hdrs)

        # 2a. Wired --sv=local under --compat=off or --preset wes (single-sample and paired
        #     somatic) MUST exit 0, stamp ##VarDictRustSv=mode=local immediately before
        #     ##reference=, and omit BND-only INFO headers.
        for bam_spec, reg_arg, extra_base, expect_preset in (
            (single_bam, ("-R", "chr7:55259400-55259600"), ["--compat=off"], False),
            (single_bam, ("-R", "chr7:55259400-55259600"), ["--preset", "wes"], True),
            (paired_bam, ("-R", "chrX:7811670-7811868"), ["--preset", "wes", "--fisher"], True),
        ):
            proc = run_cmd([*extra_base, "--sv=local"], bam_arg=bam_spec, region_or_bed=reg_arg)
            self.assertEqual(
                proc.returncode,
                0,
                f"Expected exit 0 for {extra_base + ['--sv=local']!r}, stderr={proc.stderr}",
            )
            hdrs = [ln for ln in proc.stdout.splitlines() if ln.startswith("#")]
            sv_indices = [
                i for i, h in enumerate(hdrs) if h.startswith("##VarDictRustSv=")
            ]
            self.assertEqual(
                len(sv_indices),
                1,
                f"Expected exactly one ##VarDictRustSv line for {extra_base + ['--sv=local']!r}, got {hdrs[:10]}",
            )
            sv_idx = sv_indices[0]
            self.assertEqual(hdrs[sv_idx], "##VarDictRustSv=mode=local")
            compat_idx = hdrs.index("##VarDictRustCompat=off")
            ref_idx = next(i for i, h in enumerate(hdrs) if h.startswith("##reference="))
            self.assertLess(compat_idx, sv_idx)
            if expect_preset:
                preset_idx = hdrs.index("##VarDictRustPreset=wes")
                self.assertEqual(preset_idx, compat_idx + 1)
                self.assertLess(preset_idx, sv_idx)
            self.assertEqual(
                sv_idx + 1,
                ref_idx,
                f"Expected ##VarDictRustSv=mode=local immediately before ##reference=, got {hdrs[:10]}",
            )
            self.assertIn(svtype_non_graph, hdrs)
            self.assertNotIn(svtype_graph, hdrs)
            for bh in bnd_info_headers:
                self.assertNotIn(bh, hdrs)

        # 2b. Live --sv=graph, --sv=full, and bare --sv under --compat=off or --preset wes
        #     (single-sample and paired somatic) MUST exit 0, stamp ##VarDictRustSv=mode=graph|full
        #     immediately before ##reference=, and emit SVTYPE (... BND) + MATEID/EVENT/IMPRECISE/OFFTARGET_MATE.
        for bam_spec, reg_arg, extra_base, expect_preset in (
            (single_bam, ("-R", "chr7:55259400-55259600"), ["--compat=off"], False),
            (single_bam, ("-R", "chr7:55259400-55259600"), ["--preset", "wes"], True),
            (paired_bam, ("-R", "chrX:7811670-7811868"), ["--preset", "wes", "--fisher"], True),
        ):
            for flag_arg, expected_mode in (
                ("--sv=graph", "graph"),
                ("--sv=full", "full"),
                ("--sv", "full"),
            ):
                proc = run_cmd([*extra_base, flag_arg], bam_arg=bam_spec, region_or_bed=reg_arg)
                self.assertEqual(
                    proc.returncode,
                    0,
                    f"Expected exit 0 for {extra_base + [flag_arg]!r}, stderr={proc.stderr}",
                )
                hdrs = [ln for ln in proc.stdout.splitlines() if ln.startswith("#")]
                sv_indices = [
                    i for i, h in enumerate(hdrs) if h.startswith("##VarDictRustSv=")
                ]
                self.assertEqual(len(sv_indices), 1)
                sv_idx = sv_indices[0]
                self.assertEqual(hdrs[sv_idx], f"##VarDictRustSv=mode={expected_mode}")
                compat_idx = hdrs.index("##VarDictRustCompat=off")
                ref_idx = next(i for i, h in enumerate(hdrs) if h.startswith("##reference="))
                self.assertLess(compat_idx, sv_idx)
                if expect_preset:
                    preset_idx = hdrs.index("##VarDictRustPreset=wes")
                    self.assertEqual(preset_idx, compat_idx + 1)
                    self.assertLess(preset_idx, sv_idx)
                self.assertEqual(sv_idx + 1, ref_idx)
                self.assertIn(svtype_graph, hdrs)
                self.assertNotIn(svtype_non_graph, hdrs)
                for bh in bnd_info_headers:
                    self.assertIn(bh, hdrs)

        # 2c. Loud fail-fast for --sv=graph|full + --emit-intermediate AND --sv=graph|full + AmpliconMode
        #     (-a, --preset amplicon, or auto-detected 8-column amplicon BED).
        for flag_arg, expected_mode in (("--sv=graph", "graph"), ("--sv=full", "full"), ("--sv", "full")):
            for bad_extra, reg_arg, expected_err in (
                (["--compat=off", "--emit-intermediate"], ("-R", "chr7:55259400-55259600"), "--emit-intermediate"),
                (["--compat=off", "-a", "10:0.95"], (amp_bed,), "not supported in amplicon mode"),
                (["--preset", "amplicon"], (amp_bed,), "not supported in amplicon mode"),
                (["--compat=off"], (amp_bed,), "not supported in amplicon mode"),
            ):
                proc = run_cmd([*bad_extra, flag_arg], bam_arg=single_bam, region_or_bed=reg_arg)
                self.assertNotEqual(
                    proc.returncode,
                    0,
                    f"Expected non-zero exit for {bad_extra + [flag_arg]!r}, stdout={proc.stdout[:200]}",
                )
                self.assertIn(f"--sv={expected_mode}", proc.stderr)
                self.assertIn(expected_err, proc.stderr)
                self.assertFalse(
                    any(ln.startswith("##VarDictRustSv") for ln in proc.stdout.splitlines()),
                    f"Expected zero ##VarDictRustSv lines on stdout for {bad_extra + [flag_arg]!r}: {proc.stdout}",
                )

    def test_detect_ob_mode_first_wins_case_insensitivity_and_double_dash(self):
        self.assertIsNone(detect_ob_mode(["-G", "ref.fa", "-b", "in.bam", "targets.bed"]))
        # First-wins matching cli.rs Commons-CLI duplicate semantics
        self.assertEqual(
            detect_ob_mode(["--orientation-bias=annotate", "--orientation-bias=0.20:0.75:0.05"]),
            "annotate",
        )
        self.assertEqual(
            detect_ob_mode(["--orientation-bias", "--orientation-bias=annotate"]),
            "filter",
        )
        self.assertEqual(
            detect_ob_mode(["--orientation-bias=0.10:0.80:0.01", "--orientation-bias=annotate"]),
            "filter",
        )
        # Case-insensitive =annotate matching parse_orientation_bias_spec
        self.assertEqual(detect_ob_mode(["--orientation-bias=ANNOTATE"]), "annotate")
        self.assertEqual(detect_ob_mode(["--orientation-bias=Annotate"]), "annotate")
        # "--" terminates option scanning so positional BED filenames never spoof flags
        self.assertIsNone(detect_ob_mode(["-c", "1", "--", "--orientation-bias"]))
        self.assertIsNone(detect_ob_mode(["--", "--orientation-bias=annotate"]))
        self.assertEqual(
            detect_ob_mode(["--orientation-bias=Annotate", "--", "--orientation-bias"]),
            "annotate",
        )
        # Value-taking short/long/clustered flags consume their operand token
        for val_flag in (
            "-N", "--name", "-G", "--reference", "-b", "--bam",
            "-R", "--region", "-c", "-S", "-E", "-g", "--output",
            "--stats-json", "-pN", "-uR",
        ):
            self.assertIsNone(
                detect_ob_mode([val_flag, "--orientation-bias", "targets.bed"]),
                f"{val_flag} must consume '--orientation-bias' as its value operand",
            )
            self.assertIsNone(
                detect_ob_mode([val_flag, "--orientation-bias=annotate", "targets.bed"]),
                f"{val_flag} must consume '--orientation-bias=annotate' as its value operand",
            )
        # After skipping a value-taking flag's operand, subsequent --orientation-bias is still detected
        self.assertEqual(
            detect_ob_mode(["-N", "SAMPLE_1", "--preset", "wes", "--orientation-bias=ANNOTATE", "--orientation-bias"]),
            "annotate",
        )
        # Preset wes/ctdna default to Learned ("filter" + detect_learned_ob=True), overrideable by =off or bare Fixed
        self.assertEqual(detect_ob_mode(["--preset", "wes", "targets.bed"]), "filter")
        self.assertTrue(detect_learned_ob(["--preset", "wes", "targets.bed"]))
        self.assertTrue(detect_learned_ob(["--preset=ctdna", "targets.bed"]))
        self.assertFalse(detect_learned_ob(["--preset", "wes", "--orientation-bias", "targets.bed"]))
        self.assertTrue(detect_learned_ob(["--orientation-bias=LEARN:0.02", "targets.bed"]))
        self.assertIsNone(detect_ob_mode(["--preset", "wes", "--orientation-bias=off", "targets.bed"]))
        self.assertFalse(detect_learned_ob(["--preset", "wes", "--orientation-bias=off", "targets.bed"]))
        # --hotspot & --compat=v1.1|v1.2|off detectors
        self.assertTrue(detect_hotspot(["--hotspot", "targets.bed"]))
        self.assertTrue(detect_hotspot(["--hotspot=builtin:0.001:2", "--hotspot=off"]))
        self.assertFalse(detect_hotspot(["--hotspot=off", "--hotspot=builtin"]))
        self.assertFalse(detect_hotspot(["-N", "--hotspot", "targets.bed"]))
        self.assertEqual(detect_compat_target(["--compat=1.1"]), "v1.1")
        self.assertEqual(detect_compat_target(["--preset", "wes", "--compat", "v1.2"]), "v1.2")
        self.assertEqual(detect_compat_target(["--compat=1.3"]), "v1.3")
        self.assertEqual(detect_compat_target(["--preset", "wes", "--compat", "v1.3"]), "v1.3")
        self.assertEqual(detect_compat_target(["--preset", "wes"]), "off")
        self.assertIsNone(detect_compat_target(["--compat=vardictjava"]))

    def test_detect_noise_mode_and_methylation_precedence_and_double_dash(self):
        self.assertIsNone(detect_noise_mode(["-G", "ref.fa", "-b", "in.bam", "targets.bed"]))
        self.assertEqual(detect_noise_mode(["--preset", "hifi", "targets.bed"]), "filter")
        self.assertEqual(detect_noise_mode(["--preset=ont", "targets.bed"]), "filter")
        self.assertEqual(detect_noise_mode(["--preset=ultima", "targets.bed"]), "filter")
        self.assertIsNone(detect_noise_mode(["--preset", "wes", "targets.bed"]))
        self.assertIsNone(detect_noise_mode(["--preset", "hifi", "--noise-model=off", "targets.bed"]))
        self.assertIsNone(detect_noise_mode(["--preset", "ultima", "--noise-model=off", "targets.bed"]))
        self.assertEqual(detect_noise_mode(["--preset", "hifi", "--noise-model=ANNOTATE"]), "annotate")
        self.assertEqual(
            detect_noise_mode(["--noise-model=annotate", "--noise-model=0.001"]),
            "annotate",
        )
        self.assertIsNone(detect_noise_mode(["-N", "--noise-model", "targets.bed"]))
        self.assertIsNone(detect_noise_mode(["--", "--noise-model"]))
        self.assertFalse(detect_methylation(["-N", "--methylation", "--", "--methylation"]))
        self.assertTrue(detect_methylation(["-N", "S1", "--methylation", "targets.bed"]))


if __name__ == "__main__":
    unittest.main()
