#!/usr/bin/env bash
# =============================================================================
# harness/run_portable_invariants.sh
# Fast (<12s), zero-JVM, zero-scratch/g4 portable CI invariant gate executing
# strictly against git-tracked VarDictJava test resources & harness/slices/*.bed.
#
# Enforces 5 end-to-end invariants on every PR and differential.yml run:
#   1. --compat=off --vcf-all-alleles --output out.vcf.gz --csi +
#      --preset {wgs,wes,amplicon,ctdna} + Universal .var/.vcf schema &
#      depth/ALD accounting + bcftools norm --check-ref e + tabix/bcftools view -r
#   2. Tiled (--tile-size 200/300) == Untiled (--tile-size 50000000) across
#      Simple, Paired Somatic, Amplicon (-a & -sp), Pileup (-p), Splice (-i),
#      Spanning-D seams, and SV (<DEL>, <INV>) under --compat=vardictjava|off
#   3. Live portable BAM == CRAM (samtools view -C -T) across single & paired
#      modes under both --compat=vardictjava and --compat=off
#   4. --vcf-all-alleles vs Perl var2vcf_valid.pl -A / var2vcf_paired.pl -A
#      under --compat=vardictjava (piping vardictrust --emit-intermediate)
#   5. fgumi-free v1.2.0 consensus UMI (Switch 42 NM neutralization, duplex_cnt
#      balancing, -t MI retention), 24h FFPE --orientation-bias[=annotate],
#      --preset hifi|ont Tiled == Untiled, and Wave-8 Modality 17 RNA-Seq
#      (Switch 46 splice overhang vs anchored exon TP, -i splice coordinates,
#      and Switch 48 continuous PSTD/QSTD) via samtools view -b
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)"
ROOT_DIR="$(CDPATH='' cd -- "$SCRIPT_DIR/.." && pwd)"
. "$SCRIPT_DIR/lib/portable.sh"

ensure_g4_tools_path
if [ -n "${CONDA_ROOT:-}" ] && [ -d "$CONDA_ROOT/envs/vardict-oracle/bin" ]; then
  case ":$PATH:" in
    *":$CONDA_ROOT/envs/vardict-oracle/bin:"*) ;;
    *) export PATH="$CONDA_ROOT/envs/vardict-oracle/bin:$PATH" ;;
  esac
elif [ -n "${HOME:-}" ] && [ -d "$HOME/miniconda3/envs/vardict-oracle/bin" ]; then
  case ":$PATH:" in
    *":$HOME/miniconda3/envs/vardict-oracle/bin:"*) ;;
    *) export PATH="$HOME/miniconda3/envs/vardict-oracle/bin:$PATH" ;;
  esac
fi

for _req_tool in bcftools tabix samtools perl; do
  if ! command -v "$_req_tool" >/dev/null 2>&1; then
    echo "ERROR: required tool '$_req_tool' not found on PATH" >&2
    exit 1
  fi
done
unset _req_tool

VARDICTRUST_BIN="${VARDICTRUST_BIN:-${VARDICT_BIN:-$ROOT_DIR/target/release/vardictrust}}"
if [ ! -x "$VARDICTRUST_BIN" ]; then
  cargo build -q --release -p vardictrust --manifest-path "$ROOT_DIR/Cargo.toml"
fi

ASSET_ROOT="$ROOT_DIR"
DATA_ROOT="$(resolve_data_root "$ROOT_DIR")"
if [ ! -f "$ASSET_ROOT/VarDictJava/testdata/fastas/hg19.fa" ] \
  || [ ! -d "$ASSET_ROOT/VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests" ] \
  || [ ! -f "$ASSET_ROOT/VarDictJava/VarDict/var2vcf_valid.pl" ]; then
  if [ -f "$DATA_ROOT/VarDictJava/testdata/fastas/hg19.fa" ] && [ -f "$DATA_ROOT/VarDictJava/testdata/fastas/hs38DH.fa" ]; then
    ASSET_ROOT="$DATA_ROOT"
  else
    python3 "$ROOT_DIR/harness/convert_fastas.py"
  fi
fi

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/vdr_portable_inv.XXXXXX")"
trap 'rm -rf "$WORK_TMP"' EXIT INT TERM

T0_MS="$(now_ms)"

python3 - "$VARDICTRUST_BIN" "$ROOT_DIR" "$ASSET_ROOT" "$WORK_TMP" <<'PY'
from __future__ import annotations

import concurrent.futures
import gzip
import json
import os
import re
import shutil
import struct
import subprocess
import sys

vdr, root_dir, asset_root, tmp = sys.argv[1:5]
sys.path.insert(0, os.path.join(root_dir, "harness"))
import compare_vcf  # noqa: E402

for req_tool in ("bcftools", "tabix", "samtools", "perl"):
    if shutil.which(req_tool) is None:
        raise SystemExit(f"ERROR: required tool {req_tool!r} not found on PATH")

fa_b37 = os.path.join(asset_root, "VarDictJava", "testdata", "fastas", "GRCh37.fa")
fa_hg1k = os.path.join(asset_root, "VarDictJava", "testdata", "fastas", "hg1k.fa")
fa_hg19 = os.path.join(asset_root, "VarDictJava", "testdata", "fastas", "hg19.fa")
fa_hg38 = os.path.join(asset_root, "VarDictJava", "testdata", "fastas", "hg38.fa")
fa_hs38dh = os.path.join(asset_root, "VarDictJava", "testdata", "fastas", "hs38DH.fa")

vj_bams_rel = ("VarDictJava", "src", "test", "resources", "com", "astrazeneca", "vardict", "integrationtests")
vj_bams = os.path.join(root_dir, *vj_bams_rel)
if not os.path.isdir(vj_bams):
    vj_bams = os.path.join(asset_root, *vj_bams_rel)

slices_dir = os.path.join(root_dir, "harness", "slices")

perl_valid = os.path.join(root_dir, "VarDictJava", "VarDict", "var2vcf_valid.pl")
if not os.path.isfile(perl_valid):
    perl_valid = os.path.join(asset_root, "VarDictJava", "VarDict", "var2vcf_valid.pl")

perl_paired = os.path.join(root_dir, "VarDictJava", "VarDict", "var2vcf_paired.pl")
if not os.path.isfile(perl_paired):
    perl_paired = os.path.join(asset_root, "VarDictJava", "VarDict", "var2vcf_paired.pl")

if not os.path.isdir(vj_bams):
    raise SystemExit(f"ERROR: missing portable BAM directory {vj_bams}")
for req in (fa_b37, fa_hg1k, fa_hg19, fa_hg38, fa_hs38dh, perl_valid, perl_paired):
    if not os.path.isfile(req):
        raise SystemExit(f"ERROR: missing portable asset {req}")

_bnd_locus_pat = r"(?![*=])[^\x00-\x20\x7f-\U0010ffff,;<>\[\]]+:[1-9][0-9]*"
_bnd_alt_pat = (
    rf"(?:[ACGTN]+\[{_bnd_locus_pat}\["
    rf"|\[{_bnd_locus_pat}\[[ACGTN]+"
    rf"|[ACGTN]+\]{_bnd_locus_pat}\]"
    rf"|\]{_bnd_locus_pat}\][ACGTN]+)"
)
_single_alt_pat = rf"(?:[ACGTN]+|<[A-Za-z0-9_-]+>|{_bnd_alt_pat})"
valid_alt_re = re.compile(rf"^{_single_alt_pat}(?:,{_single_alt_pat})*$")
bnd_alt_re = re.compile(rf"^{_bnd_alt_pat}$")


def verify_bgzf_header(gz_path: str) -> int:
    blocks = 0
    size = os.path.getsize(gz_path)
    with open(gz_path, "rb") as fh:
        pos = 0
        while pos < size:
            hdr = fh.read(12)
            if not hdr:
                break
            if len(hdr) < 12 or hdr[0:2] != b"\x1f\x8b" or (hdr[3] & 4) == 0:
                raise AssertionError(f"{gz_path}: invalid BGZF header at {pos}")
            xlen = struct.unpack("<H", hdr[10:12])[0]
            extra = fh.read(xlen)
            bsize = None
            idx = 0
            while idx + 4 <= len(extra):
                si1, si2, slen = extra[idx], extra[idx + 1], struct.unpack("<H", extra[idx + 2 : idx + 4])[0]
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack("<H", extra[idx + 4 : idx + 6])[0] + 1
                    break
                idx += 4 + slen
            if bsize is None:
                raise AssertionError(f"{gz_path}: missing BGZF BC subfield")
            if bsize > 28:
                blocks += 1
            pos += bsize
            fh.seek(pos)
    return blocks


def audit_universal(label: str, vcf_text: str, ref_fa: str, kind: str, vcf_gz_path: str = "", query_reg: str = "", var_text: str = "", compat_target: str = "off") -> int:
    hdrs = []
    recs = []
    for line in vcf_text.splitlines():
        if line.startswith("#"):
            hdrs.append(line)
        elif line.strip():
            recs.append(line)
    if len(hdrs) < 4 or hdrs[0] != "##fileformat=VCFv4.2" or f"##VarDictRustCompat={compat_target}" not in hdrs[:5]:
        raise AssertionError(f"{label}: missing VCFv4.2 / ##VarDictRustCompat={compat_target} header")
    if any(h.startswith("##VarDictRustUmi") for h in hdrs):
        raise AssertionError(f"{label}: unexpected ##VarDictRustUmi header")
    if not recs:
        raise AssertionError(f"{label}: expected >= 1 VCF record")

    is_paired = kind == "somatic"
    seen_somatic = set()
    for line in recs:
        cols = line.split("\t")
        chrom, pos_s, ref_a, alt_a, qual_s, _flt, info_s, fmt_s = (
            cols[0], cols[1], cols[3], cols[4], cols[5], cols[6], cols[7], cols[8]
        )
        pos = int(pos_s)
        if pos < 1 or float(qual_s) < 0.0:
            raise AssertionError(f"{label}: invalid POS/QUAL in {line}")
        if alt_a != "." and not valid_alt_re.match(alt_a):
            raise AssertionError(f"{label}: invalid ALT {alt_a!r} in {line}")
        kv = dict(x.split("=", 1) for x in info_s.split(";") if "=" in x)
        alt_tokens = [] if alt_a == "." else alt_a.split(",")
        is_bnd = kv.get("SVTYPE") == "BND" or any(bnd_alt_re.match(a) for a in alt_tokens)
        is_sv = alt_a.startswith("<")
        if is_bnd:
            if not alt_tokens or not all(bnd_alt_re.match(a) for a in alt_tokens):
                raise AssertionError(f"{label}: SVTYPE=BND with non-BND ALT {alt_a!r} in {line}")
            if len(ref_a) != 1 or ref_a not in ("A", "C", "G", "T", "N"):
                raise AssertionError(f"{label}: BND non-1bp REF {ref_a!r} in {line}")
            if kv.get("SVTYPE") != "BND":
                raise AssertionError(f"{label}: BND ALT missing SVTYPE=BND in {line}")
            if not kv.get("MATEID") or not kv.get("EVENT"):
                raise AssertionError(f"{label}: BND missing MATEID/EVENT in {line}")
            if "END" in kv or "SVLEN" in kv:
                raise AssertionError(f"{label}: BND leaked INFO/END or INFO/SVLEN in {line}")
        elif is_sv:
            end_p, svlen = int(kv["END"]), int(kv["SVLEN"])
            if alt_a == "<INS>":
                if len(ref_a) != 1 or end_p != pos or svlen <= 0:
                    raise AssertionError(f"{label}: malformed <INS> anchoring in {line}")
            elif len(ref_a) != 1 or end_p <= pos or (end_p - pos) != abs(svlen):
                raise AssertionError(f"{label}: malformed symbolic SV anchoring in {line}")
        else:
            if "END" in kv:
                raise AssertionError(f"{label}: non-SV leaked INFO/END in {line}")
            for single_alt in alt_a.split(","):
                if single_alt == "." or single_alt.startswith("<"):
                    continue
                if compat_target != "v1.1":
                    if len(ref_a) != len(single_alt):
                        if len(ref_a) > 1 and len(single_alt) > 1 and ref_a[0] == single_alt[0]:
                            raise AssertionError(f"{label}: redundant 5' prefix in {line}")
                        if pos > 1 and len(ref_a) > 1 and len(single_alt) > 1 and ref_a[-1] == single_alt[-1]:
                            raise AssertionError(f"{label}: untrimmed 3' suffix in {line}")
                    elif "," not in alt_a and int(kv.get("SHIFT3", "0")) > 0:
                        raise AssertionError(f"{label}: substitution leaked SHIFT3>0 in {line}")

        fmt_keys = fmt_s.split(":")
        n_alt = 0 if alt_a == "." else len(alt_a.split(","))
        has_ob = "OBP" in kv or "SOB" in kv or "F1R2" in fmt_keys or "F2R1" in fmt_keys
        if has_ob:
            obp_v, sob_v = float(kv["OBP"]), float(kv["SOB"])
            if not (0.0 <= obp_v <= 1.0) or not (0.0 <= sob_v <= 1.0):
                raise AssertionError(f"{label}: OBP/SOB out of [0,1] in {line}")
        if "ERRP" in kv:
            errp_v = float(kv["ERRP"])
            if not (0.0 <= errp_v <= 1.0):
                raise AssertionError(f"{label}: ERRP out of [0,1] in {line}")
        if "DMETH" in kv:
            dmeth_v = float(kv["DMETH"])
            if not (-1.0 <= dmeth_v <= 1.0):
                raise AssertionError(f"{label}: DMETH out of [-1,1] in {line}")
        has_meth = "METH" in fmt_keys
        any_vd, any_gt1 = False, False
        for smp in cols[9:]:
            vals = dict(zip(fmt_keys, smp.split(":")))
            dp, vd = int(vals["DP"]), int(vals["VD"])
            ad = [int(x) for x in vals["AD"].split(",")]
            ald = [int(x) for x in vals["ALD"].split(",")]
            if vd > dp or dp < sum(ad) or sum(ald) != vd:
                raise AssertionError(f"{label}: depth/AD/ALD accounting violation in {line}")
            if vals["GT"] == "1/0":
                raise AssertionError(f"{label}: non-canonical 1/0 GT in {line}")
            if len(ad) != (1 + n_alt):
                raise AssertionError(f"{label}: invalid AD arity in {line}")
            if has_ob:
                f1r2 = [int(x) for x in vals["F1R2"].split(",")]
                f2r1 = [int(x) for x in vals["F2R1"].split(",")]
                rd_p = [int(x) for x in vals["RD"].split(",")]
                if len(f1r2) != (1 + n_alt) or len(f2r1) != (1 + n_alt) or min(f1r2) < 0 or min(f2r1) < 0:
                    raise AssertionError(f"{label}: invalid F1R2/F2R1 Number=R arity in {line}")
                if f1r2[0] + f2r1[0] > sum(rd_p):
                    raise AssertionError(f"{label}: ref F1R2+F2R1 > RD in {line}")
                for j_i, ad_j in enumerate(ad):
                    if f1r2[j_i] + f2r1[j_i] > ad_j:
                        raise AssertionError(f"{label}: allele F1R2+F2R1 > AD in {line}")
            if has_meth:
                meth_p = vals["METH"].split(",")
                if len(meth_p) != (1 + n_alt):
                    raise AssertionError(f"{label}: invalid METH Number=R arity in {line}")
                for m_tok in meth_p:
                    if m_tok != "." and not (0.0 <= float(m_tok) <= 1.0):
                        raise AssertionError(f"{label}: METH out of [0,1] in {line}")
            if vd > 0:
                any_vd = True
            if "1" in vals["GT"]:
                any_gt1 = True
        if alt_a != "." and any_vd and not any_gt1:
            raise AssertionError(f"{label}: unobserved ALT with GT=0/0 across all samples in {line}")
        if is_paired and compat_target != "v1.1":
            for single_alt in alt_a.split(","):
                end_k = int(kv.get("END", pos)) if single_alt.startswith("<") else pos
                sk = (chrom, pos, end_k, ref_a, single_alt)
                if sk in seen_somatic:
                    raise AssertionError(f"{label}: duplicate paired somatic shadow record {sk}")
                seen_somatic.add(sk)

    if var_text:
        v_rows = [r for r in var_text.splitlines() if r.strip()]
        exp_cols = 61 if is_paired else (40 if kind == "amplicon" else 38)
        for row in v_rows:
            c = row.split("\t")
            if len(c) != exp_cols:
                raise AssertionError(f"{label}: expected {exp_cols} .var cols, got {len(c)}")
            offsets = (7, 27) if is_paired else (7,)
            for base in offsets:
                dp, vd = int(c[base]), int(c[base + 1])
                rf, rr, vf, vr = int(c[base + 2]), int(c[base + 3]), int(c[base + 4]), int(c[base + 5])
                if dp < rf + rr + vd or (vf + vr) != vd:
                    raise AssertionError(f"{label}: .var accounting violation in {row}")

    if vcf_gz_path:
        if verify_bgzf_header(vcf_gz_path) < 1:
            raise AssertionError(f"{label}: empty BGZF stream {vcf_gz_path}")
        split_out = subprocess.check_output(
            ["bcftools", "norm", "-m", "-any", vcf_gz_path],
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=120,
        )
        norm_out = subprocess.check_output(
            ["bcftools", "norm", "--check-ref", "e", "-f", ref_fa, "-"],
            input=split_out,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=120,
        )
        split_recs = [l.split("\t", 5)[:5] for l in split_out.splitlines() if l and not l.startswith("#")]
        norm_recs = [l.split("\t", 5)[:5] for l in norm_out.splitlines() if l and not l.startswith("#")]
        c_split = [
            r
            for r in split_recs
            if r[4] != "." and not r[4].startswith("<") and not bnd_alt_re.match(r[4])
        ]
        c_norm = [
            r
            for r in norm_recs
            if r[4] != "." and not r[4].startswith("<") and not bnd_alt_re.match(r[4])
        ]
        if len(split_recs) != len(norm_recs) or len(c_split) != len(c_norm):
            raise AssertionError(
                f"{label}: bcftools norm record count mismatch ({len(split_recs)}->{len(norm_recs)}, concrete {len(c_split)}->{len(c_norm)})"
            )
        for s_cols, n_cols in zip(c_split, c_norm):
            s_chr, s_pos_s, _, s_ref, s_alt = s_cols
            n_chr, n_pos_s, _, n_ref, n_alt = n_cols
            t_pos = int(s_pos_s)
            t_ref, t_alt = s_ref, s_alt
            while len(t_ref) > 1 and len(t_alt) > 1 and t_ref[-1] == t_alt[-1]:
                t_ref, t_alt = t_ref[:-1], t_alt[:-1]
            while len(t_ref) > 1 and len(t_alt) > 1 and t_ref[0] == t_alt[0]:
                t_ref, t_alt = t_ref[1:], t_alt[1:]
                t_pos += 1
            if (s_chr, t_pos, t_ref, t_alt) != (n_chr, int(n_pos_s), n_ref, n_alt):
                raise AssertionError(
                    f"{label}: non-canonical allele rewritten by bcftools norm: {(s_chr, t_pos, t_ref, t_alt)} != {(n_chr, int(n_pos_s), n_ref, n_alt)}"
                )
        if query_reg:
            bcf_q = subprocess.check_output(
                ["bcftools", "view", "-H", "-r", query_reg, vcf_gz_path],
                text=True,
                timeout=120,
            )
            if not bcf_q.strip():
                raise AssertionError(f"{label}: empty bcftools view -r {query_reg} on {vcf_gz_path}")
            tbx_q = subprocess.check_output(
                ["tabix", vcf_gz_path, query_reg],
                text=True,
                timeout=120,
            )
            if [l.split("\t")[:5] for l in bcf_q.splitlines() if l.strip()] != [l.split("\t")[:5] for l in tbx_q.splitlines() if l.strip()]:
                raise AssertionError(f"{label}: tabix vs bcftools view -r mismatch on {query_reg}")
    return len(recs)


def gate1_compat_off_and_presets() -> str:
    na_bam = os.path.join(vj_bams, "NA24385_chr_1_246981051_246981611.bam")
    hcc_pair = f"{os.path.join(vj_bams, 'HCC2218_BL_realigins.bam')}|{os.path.join(vj_bams, 'HCC2218_C_realigins.bam')}"
    sv_bam = os.path.join(vj_bams, "Colo829.chr10.DELDiscReverse.bam")

    # 1a) --compat=off --vcf-all-alleles --output .vcf.gz --csi + .var across Simple, Somatic, SV
    total = 0
    for tag, kind, fa, bam, reg, extra in [
        ("g1_simple", "simple", fa_b37, na_bam, "1:246981051-246981611", ["-f", "0.01"]),
        ("g1_somatic", "somatic", fa_hg19, hcc_pair, "chrX:7811670-7811868", ["-f", "0.001"]),
        ("g1_sv", "simple", fa_hg19, sv_bam, "chr10:89700380-89713976", ["-f", "0.001"]),
    ]:
        gz = os.path.join(tmp, f"{tag}.vcf.gz")
        subprocess.run(
            [vdr, "-G", fa, "-b", bam, "-R", reg, "--compat=off", "--vcf-all-alleles", "--fisher", "--output", gz, "--csi", "-th", "2", *extra],
            check=True,
            timeout=120,
        )
        if not os.path.isfile(gz + ".csi"):
            raise AssertionError(f"{tag}: missing .csi sidecar")
        var_txt = subprocess.check_output(
            [vdr, "-G", fa, "-b", bam, "-R", reg, "--compat=off", "--vcf-all-alleles", "--fisher", "--emit-intermediate", "-th", "2", *extra],
            text=True,
            timeout=120,
        )
        with gzip.open(gz, "rt", encoding="utf-8") as fh:
            vcf_txt = fh.read()
        total += audit_universal(tag, vcf_txt, fa, kind, gz, reg, var_txt)

    # 1b) --preset {wgs, wes, amplicon, ctdna} with --output .vcf.gz --tbi / --csi
    bed_wgs = os.path.join(tmp, "p_wgs.bed")
    with open(bed_wgs, "w", encoding="utf-8") as fh:
        fh.write("1\t246981050\t246981611\n")
    bed_wes4 = os.path.join(tmp, "p_wes.bed")
    with open(bed_wes4, "w", encoding="utf-8") as fh:
        fh.write("chrX\t7811669\t7811868\t3'_UTR\n")
    bed_wes8 = os.path.join(tmp, "p_wes8.bed")
    with open(bed_wes8, "w", encoding="utf-8") as fh:
        fh.write("chrX\t7811669\t7811868\tGENE1\t0\t+\t7811680\t7811860\n")

    preset_checks = [
        ("wgs", "simple", fa_b37, na_bam, bed_wgs, "1:246981051-246981611", "--tbi", []),
        ("wes", "somatic", fa_hg19, hcc_pair, bed_wes4, "chrX:7811670-7811868", "--csi", ["--fisher"]),
        ("amplicon", "amplicon", fa_hg19, os.path.join(vj_bams, "Colo829-18_S3-sort.bam"), os.path.join(slices_dir, "s6.bed"), "chr1:933867-934466", "--csi", []),
        ("ctdna", "simple", fa_b37, na_bam, bed_wgs, "1:246981051-246981611", "--tbi", []),
        ("ultima", "simple", fa_b37, na_bam, bed_wgs, "1:246981051-246981611", "--tbi", []),
    ]
    for pname, pkind, fa, bam, bed_p, qreg, idx_flag, pextra in preset_checks:
        pgz = os.path.join(tmp, f"preset_{pname}.vcf.gz")
        idx_ext = ".tbi" if idx_flag == "--tbi" else ".csi"
        subprocess.run(
            [vdr, "--preset", pname, *pextra, "-G", fa, "-b", bam, "--output", pgz, idx_flag, "-th", "2", bed_p],
            check=True,
            timeout=120,
        )
        if not os.path.isfile(pgz + idx_ext):
            raise AssertionError(f"preset_{pname}: missing {idx_ext} sidecar")
        with gzip.open(pgz, "rt", encoding="utf-8") as fh:
            ptxt = fh.read()
        if f"##VarDictRustPreset={pname}\n" not in ptxt:
            raise AssertionError(f"preset {pname} missing ##VarDictRustPreset={pname}")
        total += audit_universal(f"preset_{pname}", ptxt, fa, pkind, pgz, qreg)

    # Verify UCSC 8-col BED8 non-hijack under --preset wes
    wes8_txt = subprocess.check_output(
        [vdr, "--preset", "wes", "--fisher", "-G", fa_hg19, "-b", hcc_pair, "-th", "2", bed_wes8],
        text=True,
        timeout=120,
    )
    if "AMPBIAS" in wes8_txt or "GDAMP=" in wes8_txt:
        raise AssertionError("UCSC 8-col BED8 hijacked --preset wes into PCR amplicon schema")
    return f"Gate 1 PASS ({total} audited --compat=off & --preset records, .csi/.tbi + bcftools norm green)"


def gate2_tiled_vs_untiled() -> str:
    na_bam = os.path.join(vj_bams, "NA24385_chr_1_246981051_246981611.bam")

    cases = [
        ("simple", fa_b37, na_bam, ["-R", "1:246981051-246981611", "-f", "0.01"], "200", 10),
        ("somatic_s4", fa_hg19, f"{vj_bams}/HCC2218_BL_realigins.bam|{vj_bams}/HCC2218_C_realigins.bam",
         ["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "-f", "0.001", os.path.join(slices_dir, "s4.bed")], "200", 14),
        ("somatic_s5", fa_hg19, f"{vj_bams}/Zero_in_DUPSV_TUMOUR.bam|{vj_bams}/Zero_in_DUPSV_NORMAL.bam",
         ["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "-f", "0.001", "-X", "3", os.path.join(slices_dir, "s5.bed")], "200", 60),
        ("amplicon_a", fa_hg19, f"{vj_bams}/Colo829-18_S3-sort.bam",
         ["-a", "10:0.95", "-z", os.path.join(slices_dir, "s6.bed")], "200", 4),
        ("amplicon_sp", fa_b37, f"{vj_bams}/MRE11a.bam",
         ["-a", "10:0.95", "-sp", "-p", "-z", os.path.join(slices_dir, "s7.bed")], "200", 90),
        ("pileup_200", fa_b37, na_bam, ["-R", "1:246981051-246981611", "-p"], "200", 500),
        ("pileup_300", fa_b37, f"{vj_bams}/N13532.TwoDels1InsStringBoundError.bam",
         ["-R", "11:1279500-1281000", "-p"], "300", 900),
        ("splice_i", fa_hg38, f"{vj_bams}/Tcov_zero_SV_DEL_candidate3.bam",
         ["-R", "chr8:90534611-90620070", "-f", "0.1", "-i", "--emit-intermediate"], "200", 16),
        ("sv_del", fa_hg19, f"{vj_bams}/Colo829.chr10.DELDiscReverse.bam",
         ["-R", "chr10:89712340-89713976", "-f", "0.001"], "200", 1),
        ("sv_inv", fa_hg19, f"{vj_bams}/Colo829.chr20.INVSV.bam",
         ["-R", "chr20:46842755-46845755", "-f", "0.001"], "200", 10),
    ]
    checked = 0
    for name, fa, bam, args, ts, min_rows in cases:
        for compat in ("--compat=vardictjava", "--compat=off"):
            u = subprocess.check_output([vdr, "-G", fa, "-b", bam, compat, "--tile-size", "50000000", "-th", "1", *args], text=True, timeout=120)
            t = subprocess.check_output([vdr, "-G", fa, "-b", bam, compat, "--tile-size", ts, "-th", "2", *args], text=True, timeout=120)
            rows = [l for l in u.splitlines() if l.strip() and not l.startswith("#")]
            eff_min = 3 if (name == "amplicon_a" and compat == "--compat=off") else min_rows
            if len(rows) < eff_min:
                raise AssertionError(f"Gate 2 {name} ({compat}): expected >= {eff_min} rows, got {len(rows)}")
            if name == "amplicon_a":
                has_934123 = any(r.startswith("chr1\t934123\t") for r in rows)
                if (compat == "--compat=vardictjava") != has_934123:
                    raise AssertionError(f"Gate 2 amplicon_a ({compat}): unexpected Switch 45 bi==0 state at chr1:934123")
            if u != t:
                raise AssertionError(f"Gate 2 {name} ({compat}): Tiled (--tile-size {ts}) != Untiled")
            checked += 1

    # Spanning-D & far-breakpoint SV split-tile seam parity (Colo829 chr1:756320 35D & NA12878.INVSimpleSV 20:1961170)
    seam_cases = [
        ("colo829_35d_seam", fa_hg19, f"{vj_bams}/Colo829-18_S3-sort.bam|{vj_bams}/Colo829-19_S4-sort.bam",
         ["-R", "chr1:755917-756517", "-f", "0.01"]),
        ("na12878_inv_seam", fa_hs38dh, f"{vj_bams}/NA12878.chrom20.INVSimpleSV.bam",
         ["-R", "20:1961050-1961650", "-f", "0.01"]),
    ]
    for sname, sfa, sbam, sargs in seam_cases:
        for compat in ("--compat=vardictjava", "--compat=off"):
            su = subprocess.check_output([vdr, "-G", sfa, "-b", sbam, compat, "--tile-size", "50000000", "-th", "1", *sargs], text=True, timeout=120)
            st = subprocess.check_output([vdr, "-G", sfa, "-b", sbam, compat, "--tile-size", "200", "-th", "2", *sargs], text=True, timeout=120)
            if su != st:
                raise AssertionError(f"Gate 2 {sname} ({compat}): spanning-deletion / SV tile-seam Tiled != Untiled")
            checked += 1

    # Switch 50 (`tile_span_100k`): >100 kbp regions stay untiled (`tiles_count == 1`) under
    # `--compat=vardictjava|v1.1` and auto-tile (`tiles_count == 5|2`) matching `--tile-size 10000000`
    # byte-for-byte under `--compat=v1.2|v1.3|off`.
    sw50_cases = [
        ("na24631_500k", fa_b37, f"{vj_bams}/NA24631_sorted.chr1.1000k.bam",
         ["-R", "1:1-499702", "-f", "0.005"], 5),
        ("strongloh_189k", fa_hg1k, f"{vj_bams}/TumorA.StrongLOH.chr21.bam|{vj_bams}/NormalA.StrongLOH.chr21.bam",
         ["-R", "21:10996701-11186054", "-Q", "10", "-f", "0.01", "--fisher"], 2),
    ]
    for sw_name, sw_fa, sw_bam, sw_args, exp_tiles in sw50_cases:
        for compat, want_tiles in (
            ("--compat=vardictjava", 1),
            ("--compat=v1.1", 1),
            ("--compat=v1.2", exp_tiles),
            ("--compat=v1.3", exp_tiles),
            ("--compat=off", exp_tiles),
        ):
            st_p = os.path.join(tmp, f"g2_{sw_name}_{compat.split('=')[1]}.stats.json")
            auto_out = subprocess.check_output(
                [vdr, "-G", sw_fa, "-b", sw_bam, compat, "-th", "2", "--stats-json", st_p, *sw_args],
                text=True, timeout=120,
            )
            with open(st_p, encoding="utf-8") as fh:
                st_js = json.load(fh)
            if st_js.get("tiles_count") != want_tiles:
                raise AssertionError(f"Gate 2 {sw_name} ({compat}): expected tiles_count={want_tiles}, got {st_js}")
            auto_rows = [ln for ln in auto_out.splitlines() if ln.strip() and not ln.startswith("#")]
            if not auto_rows:
                raise AssertionError(f"Gate 2 {sw_name} ({compat}): produced 0 variant rows")
            if want_tiles > 1:
                unt_out = subprocess.check_output(
                    [vdr, "-G", sw_fa, "-b", sw_bam, compat, "--tile-size", "10000000", "-th", "2", *sw_args],
                    text=True, timeout=120,
                )
                if auto_out != unt_out:
                    raise AssertionError(f"Gate 2 {sw_name} ({compat}): 100kbp auto-tiled != 10Mbp untiled")
            checked += 1
    return f"Gate 2 PASS ({checked}/34 modal & Switch-50 >100kbp Tiled==Untiled checks byte-identical)"


def make_scoped_bam_and_cram(src_bam: str, ref_fa: str, chrom: str, prefix: str) -> tuple[str, str]:
    fai_len = None
    with open(ref_fa + ".fai", "r", encoding="utf-8") as fh:
        for line in fh:
            p = line.split("\t")
            if p[0] == chrom:
                fai_len = int(p[1])
                break
    if fai_len is None:
        raise AssertionError(f"{chrom} missing from {ref_fa}.fai")
    sam_raw = subprocess.check_output(["samtools", "view", "-h", src_bam, chrom], text=True, timeout=120)
    sam_clean = os.path.join(tmp, f"{prefix}.sam")
    with open(sam_clean, "w", encoding="utf-8") as out:
        out.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{chrom}\tLN:{fai_len}\n")
        for ln in sam_raw.splitlines():
            if ln.startswith("@RG") or ln.startswith("@PG"):
                out.write(ln + "\n")
            elif not ln.startswith("@") and ln.strip():
                cols = ln.split("\t")
                if cols[6] not in ("*", "=", chrom):
                    cols[6], cols[7], cols[8] = "*", "0", "0"
                out.write("\t".join(cols) + "\n")
    out_bam = os.path.join(tmp, f"{prefix}.bam")
    out_cram = os.path.join(tmp, f"{prefix}.cram")
    subprocess.run(["samtools", "view", "-b", "-o", out_bam, sam_clean], check=True, timeout=120)
    subprocess.run(["samtools", "index", out_bam], check=True, timeout=120)
    subprocess.run(["samtools", "view", "-C", "-T", ref_fa, "-o", out_cram, out_bam], check=True, timeout=120)
    subprocess.run(["samtools", "index", out_cram], check=True, timeout=120)
    return out_bam, out_cram


def gate3_portable_bam_vs_cram() -> str:
    na_bam_src = os.path.join(vj_bams, "NA24385_chr_1_246981051_246981611.bam")
    na_bam, na_cram = make_scoped_bam_and_cram(na_bam_src, fa_b37, "1", "na24385_cram")

    hcc_t_src = os.path.join(vj_bams, "HCC2218_BL_realigins.bam")
    hcc_n_src = os.path.join(vj_bams, "HCC2218_C_realigins.bam")
    hcc_t_bam, hcc_t_cram = make_scoped_bam_and_cram(hcc_t_src, fa_hg19, "chrX", "hcc2218_t")
    hcc_n_bam, hcc_n_cram = make_scoped_bam_and_cram(hcc_n_src, fa_hg19, "chrX", "hcc2218_n")

    for compat in ("--compat=vardictjava", "--compat=off"):
        b_out = subprocess.check_output(
            [vdr, "-G", fa_b37, "-b", na_bam, "-N", "NA24385", "-R", "1:246981051-246981611", "-f", "0.01", compat, "-th", "2"],
            text=True,
            timeout=120,
        )
        c_out = subprocess.check_output(
            [vdr, "-G", fa_b37, "-b", na_cram, "-N", "NA24385", "-R", "1:246981051-246981611", "-f", "0.01", compat, "-th", "2"],
            text=True,
            timeout=120,
        )
        b_rows = [l for l in b_out.splitlines() if not l.startswith("#")]
        c_rows = [l for l in c_out.splitlines() if not l.startswith("#")]
        if len(b_rows) < 10 or b_rows != c_rows:
            raise AssertionError(f"Gate 3 single-sample BAM != CRAM under {compat}")

        pb_out = subprocess.check_output(
            [vdr, "-G", fa_hg19, "-b", f"{hcc_t_bam}|{hcc_n_bam}", "-N", "TUMOR|NORMAL",
             "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "-f", "0.001", compat, "-th", "2",
             os.path.join(slices_dir, "s4.bed")],
            text=True,
            timeout=120,
        )
        pc_out = subprocess.check_output(
            [vdr, "-G", fa_hg19, "-b", f"{hcc_t_cram}|{hcc_n_cram}", "-N", "TUMOR|NORMAL",
             "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "-f", "0.001", compat, "-th", "2",
             os.path.join(slices_dir, "s4.bed")],
            text=True,
            timeout=120,
        )
        pb_rows = [l for l in pb_out.splitlines() if not l.startswith("#")]
        pc_rows = [l for l in pc_out.splitlines() if not l.startswith("#")]
        if len(pb_rows) < 14 or pb_rows != pc_rows:
            raise AssertionError(f"Gate 3 paired somatic BAM != CRAM under {compat}")
    return "Gate 3 PASS (4/4 single & paired live BAM==CRAM checks byte-identical across vardictjava & off)"


def gate4_perl_all_alleles_parity() -> str:
    na_bam = os.path.join(vj_bams, "NA24385_chr_1_246981051_246981611.bam")
    colo_pair = f"{vj_bams}/Colo829-18_S3-sort.bam|{vj_bams}/Colo829-19_S4-sort.bam"
    hcc_pair = f"{vj_bams}/HCC2218_BL_realigins.bam|{vj_bams}/HCC2218_C_realigins.bam"

    perl_cases = [
        (
            "perl_valid_simple",
            [vdr, "-G", fa_b37, "-b", na_bam, "-R", "1:246981051-246981611", "-N", "NA24385", "-f", "0.01", "--compat=vardictjava", "--fisher"],
            ["perl", perl_valid, "-N", "NA24385", "-A", "-E", "-f", "0.01"],
            ["--vcf-all-alleles", "--no-end"],
        ),
        (
            "perl_valid_amplicon",
            [vdr, "-G", fa_hg19, "-b", f"{vj_bams}/Colo829-18_S3-sort.bam", "-N", "AMP_SMP", "-a", "10:0.95", "-z", "-f", "0.01",
             "--compat=vardictjava", "--fisher", os.path.join(slices_dir, "s6.bed")],
            ["perl", perl_valid, "-N", "AMP_SMP", "-A", "-E", "-f", "0.01"],
            ["--vcf-all-alleles", "--no-end"],
        ),
        (
            "perl_paired_colo829",
            [vdr, "-G", fa_hg19, "-b", colo_pair, "-N", "TUMOR|NORMAL", "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z",
             "-f", "0.01", "--compat=vardictjava", "--fisher", os.path.join(slices_dir, "s3.bed")],
            ["perl", perl_paired, "-N", "TUMOR|NORMAL", "-A", "-f", "0.01"],
            ["--vcf-all-alleles"],
        ),
        (
            "perl_paired_hcc2218",
            [vdr, "-G", fa_hg19, "-b", hcc_pair, "-N", "TUMOR|NORMAL", "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z",
             "-f", "0.001", "--compat=vardictjava", "--fisher", os.path.join(slices_dir, "s4.bed")],
            ["perl", perl_paired, "-N", "TUMOR|NORMAL", "-A", "-f", "0.001"],
            ["--vcf-all-alleles"],
        ),
    ]
    total_compared = 0
    for cname, base_cmd, perl_cmd, rust_vcf_flags in perl_cases:
        var_out = subprocess.check_output([*base_cmd, "--emit-intermediate"], text=True, timeout=120)
        perl_vcf = subprocess.check_output(perl_cmd, input=var_out, text=True, timeout=120)
        rust_vcf = subprocess.check_output([*base_cmd, *rust_vcf_flags], text=True, timeout=120)
        p_path = os.path.join(tmp, f"{cname}_perl.vcf")
        r_path = os.path.join(tmp, f"{cname}_rust.vcf")
        with open(p_path, "w", encoding="utf-8") as fp:
            fp.write(perl_vcf)
        with open(r_path, "w", encoding="utf-8") as fr:
            fr.write(rust_vcf)
        _, lj = compare_vcf.load_vcf(p_path)
        _, lr = compare_vcf.load_vcf(r_path)
        gj, gr = compare_vcf.group(lj), compare_vcf.group(lr)
        errs = []
        if set(gj) != set(gr) or any(len(gj[k]) != len(gr[k]) for k in gj) or not lj:
            raise AssertionError(f"Gate 4 {cname} key-set mismatch: perl={len(lj)} vs rust={len(lr)}")
        for k in sorted(gj):
            for jr, rr in zip(gj[k], gr[k]):
                compare_vcf.compare_pair(k, jr, rr, 1e-6, errs, [])
        if errs:
            raise AssertionError(f"Gate 4 {cname} --vcf-all-alleles vs Perl -A mismatch: {errs[:5]}")
        total_compared += len(lj)
    return f"Gate 4 PASS (4/4 single, amplicon & paired --vcf-all-alleles == var2vcf_*.pl -A, {total_compared} alleles)"


def gate5_v120_umi_ffpe_longread() -> str:
    tsv_gz = os.path.join(root_dir, "fixtures", "v120", "v120_real_loci.tsv.gz")
    if not os.path.isfile(tsv_gz):
        raise AssertionError(f"Missing real-data v1.2.0 fixture {tsv_gz}")
    refs: dict[str, tuple[str, int, int, str]] = {}
    sams: dict[str, list[str]] = {}
    vcfs: dict[str, list[str]] = {}
    with gzip.open(tsv_gz, "rt", encoding="utf-8") as fh:
        for raw_ln in fh:
            ln = raw_ln.rstrip("\n")
            if not ln or ln.startswith("#"):
                continue
            if ln.startswith("REF\t"):
                _, grp, chrom, s1, e1, seq = ln.split("\t", 5)
                refs[grp] = (chrom, int(s1), int(e1), seq)
            elif ln.startswith("SAM\t"):
                _, grp, sam_ln = ln.split("\t", 2)
                sams.setdefault(grp, []).append(sam_ln)
            elif ln.startswith("VCF\t"):
                _, grp, vcf_ln = ln.split("\t", 2)
                vcfs.setdefault(grp, []).append(vcf_ln)

    def compile_shifted_bam(stem: str, ref_key: str, sam_key: str, *, project_r1_se: bool = False) -> tuple[str, str, str, int]:
        chrom, start1, _end1, seq = refs[ref_key]
        ref_len = len(seq)
        offset = start1 - 1
        fa_p = os.path.join(tmp, f"g5_{stem}.fa")
        if not os.path.isfile(fa_p):
            with open(fa_p, "w", encoding="utf-8") as out_fa:
                out_fa.write(f">{chrom}\n{seq}\n")
            subprocess.run(["samtools", "faidx", fa_p], check=True)
        hdr = [f"@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{chrom}\tLN:{ref_len}"]
        seen_rgs: set[str] = set()
        rows: list[tuple[int, str]] = []
        for s_ln in sams[sam_key]:
            cols = s_ln.split("\t")
            orig_flag = int(cols[1])
            if project_r1_se:
                if (orig_flag & 0x40) == 0:
                    continue
                cols[1] = str(orig_flag & 0x10)
                cols[6] = "*"
                cols[7] = "0"
                cols[8] = "0"
            else:
                pnext_g = int(cols[7])
                if pnext_g > 0:
                    cols[7] = str(max(1, min(ref_len, pnext_g - offset)))
            pos_local = int(cols[3]) - offset
            cols[3] = str(pos_local)
            for ti in range(11, len(cols)):
                tok = cols[ti]
                if tok.startswith("RG:Z:"):
                    rg_id = tok[5:]
                    if rg_id not in seen_rgs:
                        seen_rgs.add(rg_id)
                        hdr.append(f"@RG\tID:{rg_id}\tSM:{stem}")
                elif tok.startswith("SA:Z:"):
                    sa_segs: list[str] = []
                    for seg in tok[5:].split(";"):
                        if not seg:
                            continue
                        sp = seg.split(",")
                        if len(sp) >= 6 and sp[0] == chrom:
                            sp[1] = str(max(1, int(sp[1]) - offset))
                        sa_segs.append(",".join(sp))
                    cols[ti] = "SA:Z:" + ";".join(sa_segs) + (";" if sa_segs else "")
            rows.append((pos_local, "\t".join(cols)))
        rows.sort(key=lambda x: x[0])
        sam_txt = "\n".join(hdr + [r for _, r in rows]) + "\n"
        unsorted = os.path.join(tmp, f"g5_{stem}.unsorted.bam")
        bam_p = os.path.join(tmp, f"g5_{stem}.bam")
        subprocess.run(["samtools", "view", "-b", "-o", unsorted, "-"], input=sam_txt, text=True, check=True)
        subprocess.run(["samtools", "sort", "-o", bam_p, unsorted], check=True)
        os.remove(unsorted)
        subprocess.run(["samtools", "index", bam_p], check=True)
        return fa_p, bam_p, chrom, offset

    def idx_vcf(txt: str) -> dict[tuple[str, int, str, str], list[str]]:
        return {
            (c[0], int(c[1]), c[3], c[4]): c
            for ln in txt.splitlines()
            if ln and not ln.startswith("#")
            for c in [ln.split("\t")]
        }

    # 1) SRR6109255 N-masked duplex somatic: Switch 42 NM neutralization & VD rescue
    fa_r248q, bam_r248q_t, chr_r248q, off_r248q = compile_shifted_bam("tp53_t", "tp53_r248q", "tp53_r248q_tumor")
    _, bam_r248q_n, _, _ = compile_shifted_bam("tp53_n", "tp53_r248q", "tp53_r248q_normal")
    r248q_reg = f"{chr_r248q}:1-{len(refs['tp53_r248q'][3])}"
    r248q_s42 = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", f"{bam_r248q_t}|{bam_r248q_n}", "-N", "PF1|B7",
         "--preset", "ctdna", "--vcf-min-depth", "5", "--orientation-bias", "--fisher", "-R", r248q_reg, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_tp53_r248q_s42", r248q_s42, fa_r248q, "somatic")
    r248q_vj = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", f"{bam_r248q_t}|{bam_r248q_n}", "-N", "PF1|B7",
         "--compat=vardictjava", "-f", "0.002", "-r", "3", "-q", "25", "--vcf-min-depth", "5", "--fisher", "-R", r248q_reg, "-th", "2"],
        text=True, timeout=60,
    )
    k_r248q = (chr_r248q, 7674109 - off_r248q, "G", "A")
    m_s42, m_vj = idx_vcf(r248q_s42), idx_vcf(r248q_vj)
    f_s42 = dict(zip(m_s42[k_r248q][8].split(":"), m_s42[k_r248q][9].split(":")))
    f_vj = dict(zip(m_vj[k_r248q][8].split(":"), m_vj[k_r248q][9].split(":")))
    if m_s42[k_r248q][6] != "PASS" or int(f_s42["VD"]) <= int(f_vj["VD"]) or float(f_s42["NM"]) >= float(f_vj["NM"]):
        raise AssertionError(f"Gate 5 Switch 42 N-masked duplex rescue failed: {f_s42} vs {f_vj}")

    # 2) SRR6109255 double-strand duplex: duplex_cnt balancing under --orientation-bias & =annotate
    fa_766, bam_766, chr_766, off_766 = compile_shifted_bam("tp53_766", "tp53_7669304", "tp53_7669304")
    reg_766 = f"{chr_766}:1-{len(refs['tp53_7669304'][3])}"
    ob_766 = subprocess.check_output(
        [vdr, "-G", fa_766, "-b", bam_766, "-N", "PF1", "--preset", "ctdna", "--vcf-min-depth", "10",
         "-k", "0", "-P", "0", "--vcf-pmean", "0", "--no-pstd-filter", "--orientation-bias", "-R", reg_766, "-th", "2"],
        text=True, timeout=60,
    )
    ann_766 = subprocess.check_output(
        [vdr, "-G", fa_766, "-b", bam_766, "-N", "PF1", "--preset", "ctdna", "--vcf-min-depth", "10",
         "-k", "0", "-P", "0", "--vcf-pmean", "0", "--no-pstd-filter", "--orientation-bias=annotate", "-R", reg_766, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_tp53_766_ob", ob_766, fa_766, "simple")
    audit_universal("g5_tp53_766_ann", ann_766, fa_766, "simple")
    k_766 = (chr_766, 7669304 - off_766, "A", "T")
    if idx_vcf(ob_766)[k_766][6] != "PASS" or "##FILTER=<ID=OrientationBias," in ann_766:
        raise AssertionError("Gate 5 duplex_cnt balancing / annotate header check failed")

    # 3) SRR13224675 MI-tagged SE consensus: -t MI retention vs coordinate collapse
    fa_pten, bam_pten_se, chr_pten, _ = compile_shifted_bam("pten_se", "srr13224675_pten", "srr13224675_pten", project_r1_se=True)
    reg_pten = f"{chr_pten}:1-{len(refs['srr13224675_pten'][3])}"
    pten_off = subprocess.check_output(
        [vdr, "-G", fa_pten, "-b", bam_pten_se, "-N", "QGN1", "--compat=off", "-t", "-r", "1", "-f", "0.01", "-R", reg_pten, "-th", "2"],
        text=True, timeout=60,
    )
    pten_vj = subprocess.check_output(
        [vdr, "-G", fa_pten, "-b", bam_pten_se, "-N", "QGN1", "--compat=vardictjava", "-t", "-r", "1", "-f", "0.01", "-R", reg_pten, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_pten_mi_se", pten_off, fa_pten, "simple")
    m_pten_off, m_pten_vj = idx_vcf(pten_off), idx_vcf(pten_vj)
    if len(m_pten_off) <= len(m_pten_vj) or max(int(dict(zip(c[8].split(":"), c[9].split(":")))["DP"]) for c in m_pten_off.values()) < 8:
        raise AssertionError(f"Gate 5 SRR13224675 -t MI retention failed: off={len(m_pten_off)} vs vj={len(m_pten_vj)}")

    # 4) SEQC2 24h FFPE artifact (OrientationBias -> PASS under =annotate) + balanced somatic PASS
    fa_ffpe, bam_ffpe, chr_ffpe, off_ffpe = compile_shifted_bam("ffpe_art", "seqc2_ffpe_6983641", "seqc2_ffpe_6983641")
    reg_ffpe = f"{chr_ffpe}:50-420"
    ffpe_ob = subprocess.check_output(
        [vdr, "-G", fa_ffpe, "-b", bam_ffpe, "-N", "FFX_T", "--preset", "wes", "--vcf-af", "0.01", "--vcf-min-vd", "2", "--orientation-bias", "-R", reg_ffpe, "-th", "2"],
        text=True, timeout=60,
    )
    ffpe_ann = subprocess.check_output(
        [vdr, "-G", fa_ffpe, "-b", bam_ffpe, "-N", "FFX_T", "--preset", "wes", "--vcf-af", "0.01", "--vcf-min-vd", "2", "--orientation-bias=annotate", "-R", reg_ffpe, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_ffpe_ob", ffpe_ob, fa_ffpe, "simple")
    audit_universal("g5_ffpe_ann", ffpe_ann, fa_ffpe, "simple")
    k_ffpe = (chr_ffpe, 6983641 - off_ffpe, "G", "A")
    if idx_vcf(ffpe_ob)[k_ffpe][6] != "OrientationBias" or idx_vcf(ffpe_ann)[k_ffpe][6] != "PASS" or "##FILTER=<ID=OrientationBias," in ffpe_ann:
        raise AssertionError("Gate 5 SEQC2 24h FFPE OrientationBias vs annotate check failed")

    fa_som, bam_som_t, chr_som, off_som = compile_shifted_bam("som_t", "seqc2_som_7081700", "seqc2_som_7081700_tumor")
    _, bam_som_n, _, _ = compile_shifted_bam("som_n", "seqc2_som_7081700", "seqc2_som_7081700_normal")
    reg_som = f"{chr_som}:1-{len(refs['seqc2_som_7081700'][3])}"
    som_ob = subprocess.check_output(
        [vdr, "-G", fa_som, "-b", f"{bam_som_t}|{bam_som_n}", "-N", "T|N", "--preset", "wes", "--orientation-bias", "--fisher", "-R", reg_som, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_som_7081700", som_ob, fa_som, "somatic")
    if idx_vcf(som_ob)[(chr_som, 7081700 - off_som, "C", "T")][6] != "PASS":
        raise AssertionError("Gate 5 balanced somatic chr12:7081700 C>T must remain PASS")

    # 5) HG002 HiFi & HG008/HG002 ONT (--preset hifi|ont Tiled == Untiled equivalence)
    for lr_stem, lr_key, lr_preset, lr_tile in (
        ("hifi", "hg002_hifi", "hifi", "3000"),
        ("ont", "hg008_ont", "ont", "5000"),
        ("ont_ul", "hg002_ont_ul", "ont", "30000"),
    ):
        fa_lr, bam_lr, chr_lr, _ = compile_shifted_bam(lr_stem, lr_key, lr_key)
        reg_lr = f"{chr_lr}:1-{len(refs[lr_key][3])}"
        lr_extra = ["-r", "1", "-f", "0.05", "--vcf-min-vd", "1", "--vcf-min-depth", "1"]
        t_out = subprocess.check_output(
            [vdr, "-G", fa_lr, "-b", bam_lr, "-N", lr_stem, "--preset", lr_preset, *lr_extra, "--tile-size", lr_tile, "-R", reg_lr, "-th", "2"],
            text=True, timeout=60,
        )
        u_out = subprocess.check_output(
            [vdr, "-G", fa_lr, "-b", bam_lr, "-N", lr_stem, "--preset", lr_preset, *lr_extra, "--tile-size", "50000000", "-R", reg_lr, "-th", "2"],
            text=True, timeout=60,
        )
        audit_universal(f"g5_{lr_stem}", t_out, fa_lr, "simple")
        t_rows = [l for l in t_out.splitlines() if l and not l.startswith("#")]
        u_rows = [l for l in u_out.splitlines() if l and not l.startswith("#")]
        non_pvd_rows = [r for r in t_rows if "PreVcfDrop" not in r.split("\t")[6].split(";")]
        pvd_rows = [r for r in t_rows if "PreVcfDrop" in r.split("\t")[6].split(";")]
        if (
            not non_pvd_rows
            or t_rows != u_rows
            or f"##VarDictRustPreset={lr_preset}" not in t_out
            or "##FILTER=<ID=NM" in t_out
            or not any(r.split("\t")[6] == "PASS" for r in non_pvd_rows)
            or not all(set(r.split("\t")[6].split(";")) <= {"PASS", "PolymerNoise"} for r in non_pvd_rows)
            or any("PASS" in r.split("\t")[6].split(";") for r in pvd_rows)
        ):
            raise AssertionError(
                f"Gate 5 {lr_stem} (--preset {lr_preset}) Tiled==Untiled / PASS check failed ({len(t_rows)} vs {len(u_rows)})"
            )

    # 6) Wave-8 Modality 17 spliced RNA-Seq: Switch 46 overhang drop vs anchored exon TP,
    #    GIAB STAR GM24385 & GM26105 Tiled==Untiled + -i (intron_start1 - 1)-intron_end1, & Switch 48 PSTD
    fa_s6a, bam_s6a, chr_s6a, off_s6a = compile_shifted_bam("rna_s6a", "rna_s6a_90534538", "rna_s6a_90534538")
    pos_s6a = 90534538 - off_s6a
    reg_s6a = f"{chr_s6a}:{pos_s6a - 50}-{pos_s6a + 50}"
    s6a_vj = subprocess.check_output(
        [vdr, "-G", fa_s6a, "-b", bam_s6a, "-N", "rna_s6a", "--compat=vardictjava", "-f", "0.05", "-R", reg_s6a, "-th", "2"],
        text=True, timeout=60,
    )
    s6a_off = subprocess.check_output(
        [vdr, "-G", fa_s6a, "-b", bam_s6a, "-N", "rna_s6a", "--compat=off", "-f", "0.05", "-P", "0", "-R", reg_s6a, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_rna_s6a_off", s6a_off, fa_s6a, "simple")
    k_s6a = (chr_s6a, pos_s6a, "T", "C")
    if idx_vcf(s6a_vj)[k_s6a][6] != "PASS" or "p8" not in idx_vcf(s6a_off)[k_s6a][6].split(";"):
        raise AssertionError("Gate 5 Switch 46 rna_s6a un-anchored splice overhang check failed")

    fa_npe, bam_npe, chr_npe, off_npe = compile_shifted_bam("npe_tcov", "npe_tcov_140380287", "npe_tcov_140380287")
    pos_npe = 140380287 - off_npe
    reg_npe = f"{chr_npe}:{pos_npe - 40}-{pos_npe + 40}"
    npe_off = subprocess.check_output(
        [vdr, "-G", fa_npe, "-b", bam_npe, "-N", "npe_tcov", "--compat=off", "-f", "0.05", "-R", reg_npe, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_npe_tcov_off", npe_off, fa_npe, "simple")
    npe_rec = idx_vcf(npe_off)[(chr_npe, pos_npe, "C", "G")]
    npe_kv = dict(x.split("=", 1) for x in npe_rec[7].split(";") if "=" in x)
    if npe_rec[6] != "PASS" or float(npe_kv["PSTD"]) <= 1.0:
        raise AssertionError(f"Gate 5 NPE_tcov anchored exon PASS / Switch 48 continuous PSTD check failed: {npe_rec}")

    cigar_re_g5 = re.compile(r"(\d+)([MIDNSHP=X])")
    for giab_smp, sam_grp in (("GM24385", "gm24385_rnaseq_10623102"), ("GM26105", "gm26105_rnaseq_10623102")):
        fa_gr, bam_gr, chr_gr, off_gr = compile_shifted_bam(giab_smp.lower(), "hg002_star_rnaseq", sam_grp)
        pos_gr = 10623102 - off_gr
        reg_gr = f"{chr_gr}:{max(1, pos_gr - 2500)}-{pos_gr + 2500}"
        gr_t = subprocess.check_output(
            [vdr, "-G", fa_gr, "-b", bam_gr, "-N", giab_smp, "--compat=off", "-f", "0.05", "--tile-size", "1000", "-R", reg_gr, "-th", "2"],
            text=True, timeout=60,
        )
        gr_u = subprocess.check_output(
            [vdr, "-G", fa_gr, "-b", bam_gr, "-N", giab_smp, "--compat=off", "-f", "0.05", "--tile-size", "50000000", "-R", reg_gr, "-th", "2"],
            text=True, timeout=60,
        )
        audit_universal(f"g5_{giab_smp}", gr_t, fa_gr, "simple")
        if gr_t != gr_u:
            raise AssertionError(f"Gate 5 {giab_smp} STAR RNA-Seq Tiled != Untiled")
        sp_out = subprocess.check_output(
            [vdr, "-G", fa_gr, "-b", bam_gr, "-N", giab_smp, "-R", reg_gr, "-i", "-th", "1"],
            text=True, timeout=60,
        )
        sp_rows = [l.split("\t") for l in sp_out.splitlines() if l.strip()]
        sam_gr = subprocess.check_output(["samtools", "view", bam_gr], text=True)
        exp_introns = set()
        for sln in sam_gr.splitlines():
            sc = sln.split("\t")
            rp = int(sc[3])
            for ns, op in cigar_re_g5.findall(sc[5]):
                nv = int(ns)
                if op in ("M", "D", "=", "X"):
                    rp += nv
                elif op == "N":
                    exp_introns.add(f"{rp - 1}-{rp + nv - 1}")
                    rp += nv
        if not sp_rows or any(r[0] != giab_smp or r[1] != chr_gr or r[2] not in exp_introns for r in sp_rows):
            raise AssertionError(f"Gate 5 {giab_smp} -i (intron_start1 - 1)-intron_end1 check failed: {sp_rows}")

    # 7) Phase-2 Long-Read SA:Z <INV> (< -L explicit REF/ALT vs >= -L symbolic <INV> + Switch 49 BND interop),
    #    --methylation cis-ASM, & --noise-model PolymerNoise
    fa_inv, bam_inv, chr_inv, off_inv = compile_shifted_bam("hifi_inv", "inv_10807816", "hg002_hifi_inv_10807816")
    reg_inv = f"{chr_inv}:1-{len(refs['inv_10807816'][3])}"
    inv_exp_txt = subprocess.check_output(
        [vdr, "-G", fa_inv, "-b", bam_inv, "-N", "HG002", "--preset", "hifi", "-R", reg_inv, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_hifi_inv_explicit", inv_exp_txt, fa_inv, "simple")
    if "\t<INV>\t" in inv_exp_txt or not any(
        len(c[3]) == 618 and len(c[4]) == 618 and c[6] == "PASS" and ";SPLITREAD=4;" in c[7]
        for l in inv_exp_txt.splitlines() if l and not l.startswith("#")
        for c in [l.split("\t")]
    ):
        raise AssertionError(f"Gate 5 SA:Z < -L 1000 618-bp inversion must materialize explicit 618-bp REF/ALT:\n{inv_exp_txt}")
    inv_txt = subprocess.check_output(
        [vdr, "-G", fa_inv, "-b", bam_inv, "-N", "HG002", "--preset", "hifi", "-L", "100", "-R", reg_inv, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_hifi_inv", inv_txt, fa_inv, "simple")
    k_inv = (chr_inv, 10807816 - off_inv, "T", "<INV>")
    inv_row_c = idx_vcf(inv_txt)[k_inv]
    exp_end_inv = 10808434 - off_inv
    if inv_row_c[6] != "PASS" or f";END={exp_end_inv};" not in inv_row_c[7] or ";SVLEN=618;" not in inv_row_c[7]:
        raise AssertionError(f"Gate 5 SA:Z chr20:10807816 -L 100 <INV> local END={exp_end_inv} / SVLEN=618 check failed: {inv_row_c}")
    inv_vcf_p = os.path.join(tmp, "g5_inv.vcf")
    bnd_vcf_p = os.path.join(tmp, "g5_sv196_bnd.vcf")
    sv196_row = next(r for r in vcfs["hg008_v06_sv_chr20"] if "\tSV_196\t" in r).split("\t")[:8]
    ref_b0 = refs["inv_10807816"][3][0]
    sv196_row[0], sv196_row[1], sv196_row[3], sv196_row[4], sv196_row[6] = (
        chr_inv, "1", ref_b0, f"{ref_b0}]{chr_inv}:11]", "PASS"
    )
    declared_info = {
        m.group(1)
        for hln in inv_txt.splitlines()
        for m in [re.match(r"^##INFO=<ID=([^,>]+),", hln)]
        if m
    }
    with open(inv_vcf_p, "w", encoding="utf-8") as out_i:
        out_i.write(inv_txt)
    with open(bnd_vcf_p, "w", encoding="utf-8") as out_b:
        for hln in inv_txt.splitlines():
            if hln.startswith("##"):
                out_b.write(hln + "\n")
            elif hln.startswith("#CHROM\t"):
                out_b.write('##ALT=<ID=BND,Description="Breakend">\n')
                for ikv in sv196_row[7].split(";"):
                    ik = ikv.split("=", 1)[0]
                    if ik and ik not in declared_info:
                        declared_info.add(ik)
                        if "=" in ikv:
                            out_b.write(f'##INFO=<ID={ik},Number=.,Type=String,Description="{ik}">\n')
                        else:
                            out_b.write(f'##INFO=<ID={ik},Number=0,Type=Flag,Description="{ik}">\n')
                out_b.write(hln + "\n")
                break
        out_b.write("\t".join([*sv196_row, "GT:DP:VD:AD:AF:RD:ALD", "0/1:30:12:18,12:0.4:9,9:6,6"]) + "\n")
    for vp in (inv_vcf_p, bnd_vcf_p):
        subprocess.run(["bgzip", "-f", vp], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", vp + ".gz"], check=True)
    cat_p = os.path.join(tmp, "g5_merged_sv_bnd.vcf.gz")
    cat_r = subprocess.run(["bcftools", "concat", "-a", "-Oz", "-o", cat_p, bnd_vcf_p + ".gz", inv_vcf_p + ".gz"], capture_output=True, text=True, check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", cat_p], check=True)
    nrm_r = subprocess.run(["bcftools", "norm", "--check-ref", "e", "-f", fa_inv, cat_p], capture_output=True, text=True, check=True)
    if "[W::" in (cat_r.stderr or "") or "[W::" in (nrm_r.stderr or "") or "SV_196" not in nrm_r.stdout:
        raise AssertionError(f"Gate 5 Switch 49 bcftools concat/norm warning: {cat_r.stderr!r} / {nrm_r.stderr!r}")

    fa_asm, bam_asm, chr_asm, off_asm = compile_shifted_bam("hifi_asm", "hg002_hifi_asm_10020969", "hg002_hifi_asm_10020969")
    pos_asm = 10020969 - off_asm
    asm_txt = subprocess.check_output(
        [vdr, "-G", fa_asm, "-b", bam_asm, "-N", "HG002", "--preset", "hifi", "--methylation", "-R", f"{chr_asm}:{pos_asm - 30}-{pos_asm + 30}", "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_hifi_asm", asm_txt, fa_asm, "simple")
    asm_c = idx_vcf(asm_txt)[(chr_asm, pos_asm, "C", "A")]
    asm_kv = dict(x.split("=", 1) for x in asm_c[7].split(";") if "=" in x)
    if asm_c[6] != "PASS" or float(asm_kv["DMETH"]) > -0.30 or float(asm_kv["ERRP"]) != 0.0:
        raise AssertionError(f"Gate 5 HiFi cis-CpG ASM / ERRP=0 check failed: {asm_c}")

    fa_st, bam_st_t, chr_st, off_st = compile_shifted_bam("ont_st_t", "hg008_ont_stutter_11349710", "hg008_ont_t_stutter_11349710")
    _, bam_st_n, _, _ = compile_shifted_bam("ont_st_n", "hg008_ont_stutter_11349710", "hg008_ont_n_stutter_11349710")
    pos_st = 11349710 - off_st
    reg_st = f"{chr_st}:{pos_st - 40}-{pos_st + 40}"
    st_flt = subprocess.check_output(
        [vdr, "-G", fa_st, "-b", f"{bam_st_t}|{bam_st_n}", "-N", "T|N", "--preset", "ont", "-r", "3", "--vcf-min-vd", "3", "--fisher", "-R", reg_st, "-th", "2"],
        text=True, timeout=60,
    )
    st_ann = subprocess.check_output(
        [vdr, "-G", fa_st, "-b", f"{bam_st_t}|{bam_st_n}", "-N", "T|N", "--preset", "ont", "--noise-model=annotate", "-r", "3", "--vcf-min-vd", "3", "--fisher", "-R", reg_st, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_ont_stutter_flt", st_flt, fa_st, "somatic")
    audit_universal("g5_ont_stutter_ann", st_ann, fa_st, "somatic")
    k_st = (chr_st, pos_st, "T", "TA")
    if "PolymerNoise" not in idx_vcf(st_flt)[k_st][6].split(";") or idx_vcf(st_ann)[k_st][6] != "PASS":
        raise AssertionError("Gate 5 ONT PolymerNoise vs --noise-model=annotate check failed")

    # 8) PR 3 CLI invariants: --compat=v1.1 vs v1.2 vs v1.3, --hotspot Policy B (duplex VD=1 rescue vs overhang block),
    #    and --orientation-bias=learn[:MAX_FDR] (NetAsym12 header + OBP patch) vs --orientation-bias=off
    r248q_v11 = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", f"{bam_r248q_t}|{bam_r248q_n}", "-N", "PF1|B7",
         "--preset", "ctdna", "--compat=v1.1", "--vcf-min-depth", "5", "--fisher", "-R", r248q_reg, "-th", "2"],
        text=True, timeout=60,
    )
    r248q_v12 = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", f"{bam_r248q_t}|{bam_r248q_n}", "-N", "PF1|B7",
         "--preset", "ctdna", "--compat=v1.2", "--vcf-min-depth", "5", "--fisher", "-R", r248q_reg, "-th", "2"],
        text=True, timeout=60,
    )
    r248q_v13 = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", f"{bam_r248q_t}|{bam_r248q_n}", "-N", "PF1|B7",
         "--preset", "ctdna", "--compat=v1.3", "--vcf-min-depth", "5", "--fisher", "-R", r248q_reg, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_tp53_v11", r248q_v11, fa_r248q, "somatic", compat_target="v1.1")
    audit_universal("g5_tp53_v12", r248q_v12, fa_r248q, "somatic", compat_target="v1.2")
    audit_universal("g5_tp53_v13", r248q_v13, fa_r248q, "somatic", compat_target="v1.3")
    m_v11_g5, m_v12_g5, m_v13_g5 = idx_vcf(r248q_v11), idx_vcf(r248q_v12), idx_vcf(r248q_v13)
    fmt_v11_g5 = dict(zip(m_v11_g5[k_r248q][8].split(":"), m_v11_g5[k_r248q][9].split(":")))
    fmt_v12_g5 = dict(zip(m_v12_g5[k_r248q][8].split(":"), m_v12_g5[k_r248q][9].split(":")))
    fmt_v13_g5 = dict(zip(m_v13_g5[k_r248q][8].split(":"), m_v13_g5[k_r248q][9].split(":")))
    vd_v11_g5, vd_v12_g5, vd_v13_g5 = int(fmt_v11_g5["VD"]), int(fmt_v12_g5["VD"]), int(fmt_v13_g5["VD"])
    if (
        vd_v11_g5 != int(f_vj["VD"])
        or vd_v12_g5 != int(f_s42["VD"])
        or vd_v13_g5 != int(f_s42["VD"])
        or fmt_v11_g5["PSTD"] != "1"
        or float(fmt_v12_g5["PSTD"]) <= 1.0
        or float(fmt_v13_g5["PSTD"]) <= 1.0
    ):
        raise AssertionError(
            f"Gate 5 --compat=v1.1 vs v1.2 vs v1.3 switch pinning failed: v11={fmt_v11_g5}, v12={fmt_v12_g5}, v13={fmt_v13_g5}"
        )

    # Build VD=1 true per-base duplex BAM (`PF1:54791` R1 + WT `tp53_r248q_normal`) vs single-strand overhang (`bd:B:s` zeroed)
    sams["tp53_vd1_true"] = list(sams["tp53_r248q_normal"]) + [s for s in sams["tp53_r248q_tumor"] if s.startswith("PF1:54791\t99\t")]
    sams["tp53_vd1_ovh"] = list(sams["tp53_r248q_normal"]) + [
        re.sub(r"\bbd:B:s,[0-9,]+", lambda m: "bd:B:s," + ",".join("0" for _ in m.group(0).split(",")[1:]), s)
        for s in sams["tp53_r248q_tumor"] if s.startswith("PF1:54791\t99\t")
    ]
    _, bam_vd1_true, _, _ = compile_shifted_bam("tp53_vd1_true", "tp53_r248q", "tp53_vd1_true")
    _, bam_vd1_ovh, _, _ = compile_shifted_bam("tp53_vd1_ovh", "tp53_r248q", "tp53_vd1_ovh")
    hs_vcf_g5 = os.path.join(tmp, "g5_tp53_hotspot.vcf")
    with open(hs_vcf_g5, "w", encoding="utf-8") as fh:
        fh.write(f"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{chr_r248q}\t{k_r248q[1]}\t.\tG\tA\t.\t.\t.\n")
    hs_true_out = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", bam_vd1_true, "-N", "PF1", "--preset", "ctdna", "--vcf-min-depth", "4",
         f"--hotspot={hs_vcf_g5}", "-R", r248q_reg, "-th", "1"],
        text=True, timeout=60,
    )
    hs_ovh_out = subprocess.check_output(
        [vdr, "-G", fa_r248q, "-b", bam_vd1_ovh, "-N", "PF1", "--preset", "ctdna", "--vcf-min-depth", "4",
         f"--hotspot={hs_vcf_g5}", "-R", r248q_reg, "-th", "1"],
        text=True, timeout=60,
    )
    audit_universal("g5_hs_vd1_true", hs_true_out, fa_r248q, "simple")
    m_hs_true, m_hs_ovh = idx_vcf(hs_true_out), idx_vcf(hs_ovh_out)
    if (
        "##INFO=<ID=HOTSPOT,Number=0,Type=Flag," not in hs_true_out
        or m_hs_true.get(k_r248q, [""] * 8)[6] != "PASS"
        or ";HOTSPOT" not in m_hs_true[k_r248q][7]
        or m_hs_ovh.get(k_r248q, [""] * 8)[6] == "PASS"
    ):
        raise AssertionError(f"Gate 5 --hotspot Policy B check failed: true={m_hs_true.get(k_r248q)}, ovh={m_hs_ovh.get(k_r248q)}")

    ffpe_lrn = subprocess.check_output(
        [vdr, "-G", fa_ffpe, "-b", bam_ffpe, "-N", "FFX_T", "--preset", "wes", "--vcf-af", "0.01", "--vcf-min-vd", "2",
         "--orientation-bias=learn:0.15", "-R", reg_ffpe, "-th", "2"],
        text=True, timeout=60,
    )
    ffpe_off_ob = subprocess.check_output(
        [vdr, "-G", fa_ffpe, "-b", bam_ffpe, "-N", "FFX_T", "--preset", "wes", "--vcf-af", "0.01", "--vcf-min-vd", "2",
         "--orientation-bias=off", "-R", reg_ffpe, "-th", "2"],
        text=True, timeout=60,
    )
    audit_universal("g5_ffpe_lrn", ffpe_lrn, fa_ffpe, "simple")
    audit_universal("g5_ffpe_off_ob", ffpe_off_ob, fa_ffpe, "simple")
    if (
        "##VarDictRustOrientationPrior=model=NetAsym12;" not in ffpe_lrn
        or idx_vcf(ffpe_lrn)[k_ffpe][6] != "OrientationBias"
        or "##VarDictRustOrientationPrior=" in ffpe_off_ob
        or "##INFO=<ID=OBP," in ffpe_off_ob
    ):
        raise AssertionError("Gate 5 --orientation-bias=learn:0.15 vs =off check failed")

    return "Gate 5 PASS (fgumi-free Switch 42, --compat=v1.1|v1.2|v1.3, --hotspot Policy B, Learned NetAsym OB, SA:Z <INV>, --methylation ASM, --noise-model, & RNA-Seq)"


max_workers = min(5, max(1, (os.cpu_count() or 2) // 2))
with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
    futs = [
        pool.submit(gate1_compat_off_and_presets),
        pool.submit(gate2_tiled_vs_untiled),
        pool.submit(gate3_portable_bam_vs_cram),
        pool.submit(gate4_perl_all_alleles_parity),
        pool.submit(gate5_v120_umi_ffpe_longread),
    ]
    for fut in futs:
        print("  " + fut.result())
PY

python3 "$ROOT_DIR/harness/confusion_ratchet.py" --check-portable

ELAPSED_MS=$(( $(now_ms) - T0_MS ))
echo "PASS run_portable_invariants: all 5 portable invariant gates + confusion ratchet green (${ELAPSED_MS}ms)"
