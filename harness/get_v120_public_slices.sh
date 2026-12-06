#!/usr/bin/env bash
# =============================================================================
# harness/get_v120_public_slices.sh
# Idempotent, SHA-256-pinned ingestion, inline UMI extraction, alignment, and
# bounded range-streaming of all 5 real public v1.2.0 sequencing cohorts
# (Modalities 13-17: Duplex/Simplex UMI, FDA SEQC2 2h/6h/24h FFPE WES, NIST GIAB
# HG002 PacBio HiFi Revio, NIST GIAB HG008/HG002 Oxford Nanopore R10.4.1 &
# ONT-UL, and NIST GIAB HG002 GM24385/GM26105 STAR Spliced mRNA-Seq) into
# scratch/g4/v120/ (zero binary fixtures staged in git).
#
# Clinical & Reference Provenance Registry:
# 1. Modality 13 — Real Clinical Duplex & Simplex UMI via Fulcrum fgumi 0.9.0 (v120/umi/):
#    - Duplex-Seq: ENA PRJNA412416 human TP53 CRISPR-DS (Nachmanson et al.,
#      Genome Res. 2018, DOI: 10.1101/gr.235291.118; SRR6109255 PF1 peritoneal
#      fluid & SRR6109262 B7 matched normal blood TP53 capture).
#      10M1S+T inline duplex UMI extracted via fgumi extract -> fgumi fastq |
#      bwa mem -p -K 150000000 -Y | fgumi zipper -> fgumi sort --order
#      template-coordinate -> fgumi group --strategy paired -> fgumi duplex
#      --min-reads 1 -> bwa mem + fgumi zipper -> fgumi filter --min-reads 2,1,1
#      --max-base-error-rate 0.05 --min-base-quality 30
#      --require-single-strand-agreement true --reverse-per-base-tags, producing
#      both raw sliced BAMs (.tp53_raw.bam) and duplex consensus BAMs
#      (.tp53_duplex.bam) on chr17:7660000-7690000.
#    - Simplex UMI: FDA SEQC2 Oncopanel QIAseq V3 Single-Primer Extension (SPE)
#      cohort (Gong et al., Sci. Data 2022, DOI: 10.1038/s41597-022-01359-6;
#      ENA SRP295113 SRR13224707 SampleA, SRR13224695 SampleB, SRR13224675
#      SampleAC5 0.5-1% ctDNA), extracting synced raw pairs (+T 12M11S+T) via
#      fgumi extract -> bwa mem + zipper -> sort -> group --strategy adjacency
#      -> simplex --min-reads 1 -> bwa mem + zipper -> filter --min-reads 1
#      --reverse-per-base-tags.
# 2. Modality 14 — Official FDA SEQC2 2h/6h/24h Formalin-Fixed (FFPE) WES (v120/ffpe/):
#    - Xiao et al., Nat. Biotechnol. 2021 (DOI: 10.1038/s41587-021-00994-5):
#      FFX_IL_T_2h_1|FFX_IL_N_2h_2, FFX_IL_T_6h_1|FFX_IL_N_6h_2, and
#      FFX_IL_T_24h_1|FFX_IL_N_24h_2 (.bwa.dedup.bam) streamed across SEQC2
#      slices.bed with pinned .bwa.dedup.bai SHA-256 digests, plus
#      PRJNA730887 SRR15202213 24h FFPE Illumina oncopanel SampleB slice.
# 3. Modality 15 — Multi-Individual NIST GIAB PacBio HiFi Revio (v120/hifi/, N=4 individuals):
#    - HG002 PacBio HiFi Revio 48x (chr20:10000000-11500000 against v4.2.1 truth)
#      plus HG002 CMRG v1.00 window (chr20:45898000-45913000 + CMRG truth VCF/BED).
#    - HG003 PacBio HiFi Revio 46x (chr20:10000000-10500000 + GIAB v4.2.1 truth VCF/BED).
#    - Paired HG008-T 116x | HG008-N-P 35x PacBio HiFi Revio (chr20:10000000-11500000
#      somatic smvar/0-SV specificity window + 4 positive GIAB V0.6 somatic SV windows).
#    - Paired with NA12878 (HG001) HiFi in scratch/g4/multimodal/platinum_s2{a,b,c}.bam.
# 4. Modality 16 — Multi-Individual NIST GIAB ONT R10.4.1 Dorado & ONT-UL (v120/ont/, N=3 individuals):
#    - HG008-T 63x UCSC ONT R10.4.1 Dorado + matched HG008-N-P 41x Northeastern
#      ONT R10.4.1 Dorado streamed on chr20:10000000-11500000 (1.5 Mbp, covering
#      NIST v0.4 somatic SNV+INDEL truth calls & 0-SV specificity), plus 4 positive
#      NIST GIAB V0.6 somatic SV windows (chr20:21975000-22030000, 38425000-38435000,
#      40905000-40910000, 51790000-51805000 + V0.6 SV truth VCF/BED).
#    - HG002 UCSC PromethION ONT-UL (HG002_GRCh38_ONT-UL_UCSC_20200508.phased.bam,
#      chr20:10000000-11500000) with >50 kbp reads overhanging 50 kbp tile boundaries.
#    - HG003 UCSC PromethION ONT-UL (HG003_GRCh38_ONT-UL_UCSC_20200508.bam,
#      chr20:10000000-10500000 against GIAB v4.2.1 HG003 truth).
# 5. Modality 17 — NIST GIAB HG002 STAR Spliced mRNA-Seq (v120/rnaseq/):
#    - GM24385 (LCL) & GM26105 (iPSC) Google/Illumina STAR GRCh38 mRNA-Seq
#      (hg002_gm24385.mrna.grch38.bam & hg002_gm26105.mrna.grch38.bam) streamed
#      on chr20:10000000-11500000 (1.5 Mbp) with expressed exonic rnaseq_eval.bed
#      and splice-flank near_splice_eval.bed intersected against GIAB v4.2.1 HC.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -n "${PORTABLE_SH_OVERRIDE:-}" ]; then
    PORTABLE_SH="$PORTABLE_SH_OVERRIDE"
    if [ ! -f "$PORTABLE_SH" ]; then
        echo "ERROR: portable.sh not found at $PORTABLE_SH" >&2
        exit 1
    fi
    if [ -n "${ROOT_DIR:-}" ]; then
        ROOT_DIR="$(cd "$ROOT_DIR" && pwd)"
    else
        ROOT_DIR="$(cd "$(dirname "$PORTABLE_SH")/../.." && pwd)"
    fi
elif [ -n "${ROOT_DIR:-}" ]; then
    ROOT_DIR="$(cd "$ROOT_DIR" && pwd)"
    PORTABLE_SH="$ROOT_DIR/harness/lib/portable.sh"
elif [ -f "$SCRIPT_DIR/lib/portable.sh" ]; then
    ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
    PORTABLE_SH="$SCRIPT_DIR/lib/portable.sh"
elif [ -f "$(pwd)/harness/lib/portable.sh" ]; then
    ROOT_DIR="$(pwd)"
    PORTABLE_SH="$ROOT_DIR/harness/lib/portable.sh"
else
    _git_top="$(git rev-parse --show-toplevel 2>/dev/null || true)"
    if [ -n "$_git_top" ] && [ -f "$_git_top/harness/lib/portable.sh" ]; then
        ROOT_DIR="$_git_top"
        PORTABLE_SH="$ROOT_DIR/harness/lib/portable.sh"
    else
        echo "ERROR: unable to locate harness/lib/portable.sh; set PORTABLE_SH_OVERRIDE or ROOT_DIR" >&2
        exit 1
    fi
    unset _git_top
fi

if [ ! -f "$PORTABLE_SH" ]; then
    echo "ERROR: portable.sh not found at $PORTABLE_SH" >&2
    exit 1
fi
source "$PORTABLE_SH"

ensure_g4_tools_path
for _conda_env in "${CONDA_ROOT:-${HOME:-}/miniconda3}/envs/g4-tools/bin" \
                  "${CONDA_ROOT:-${HOME:-}/miniconda3}/envs/vardict-oracle/bin" \
                  "${CONDA_ROOT:-${HOME:-}/miniforge3}/envs/g4-tools/bin" \
                  "${CONDA_ROOT:-${HOME:-}/miniforge3}/envs/vardict-oracle/bin"; do
    if [ -d "$_conda_env" ]; then
        case ":$PATH:" in
            *":$_conda_env:"*) ;;
            *) export PATH="$_conda_env:$PATH" ;;
        esac
    fi
done
unset _conda_env

for _req_tool in bwa samtools bcftools tabix perl python3 curl gzip fgumi; do
    if ! command -v "$_req_tool" >/dev/null 2>&1; then
        echo "ERROR: required tool '$_req_tool' not found on PATH ($PATH)" >&2
        exit 1
    fi
done
unset _req_tool

DATA_ROOT="$(resolve_data_root "$ROOT_DIR")"
G4_DIR="${DATA_DIR:-$DATA_ROOT/scratch/g4}"
OUT_DIR="${V120_DIR:-$G4_DIR/v120}"
RAW_DIR="$OUT_DIR/raw"
ENA_DIR="$RAW_DIR/ena"
FASTQ_DIR="$OUT_DIR/fastq"
BAI_CACHE_DIR="$OUT_DIR/.bai_cache"
UMI_DIR="$OUT_DIR/umi"
FFPE_DIR="$OUT_DIR/ffpe"
HIFI_DIR="$OUT_DIR/hifi"
ONT_DIR="$OUT_DIR/ont"
RNASEQ_DIR="$OUT_DIR/rnaseq"

GRCH38_REF="$G4_DIR/ref/d1vd1/GRCh38.d1.vd1.fa"
GRCH38_DICT="${GRCH38_REF%.fa}.dict"
GIAB_REF="$G4_DIR/ref/giabv3/GRCh38_GIABv3.fa"

V120_SCHEMA_VERSION="v1.2.0-5modalities-fgumi-rnaseq-longread-ffpe-r3"
DONE_STAMP="$OUT_DIR/.done"
MANIFEST_FILE="$OUT_DIR/.v120_manifest.sha256"
T0_MS="$(now_ms)"

# -----------------------------------------------------------------------------
# Fast-path idempotent cache check (<2s when already staged & SHA-256 verified)
# -----------------------------------------------------------------------------
if [ "${FORCE_RESTAGE:-0}" != "1" ] && [ -f "$DONE_STAMP" ] && [ -s "$MANIFEST_FILE" ] \
   && [ "$(cat "$DONE_STAMP" 2>/dev/null || true)" = "$V120_SCHEMA_VERSION" ]; then
    if python3 - "$OUT_DIR" "$MANIFEST_FILE" "$GRCH38_REF" "$GRCH38_DICT" "$GIAB_REF" <<'PY'
import concurrent.futures, hashlib, os, subprocess, sys

out_dir, manifest_path, grch38_ref, grch38_dict, giab_ref = sys.argv[1:6]
for ref in (grch38_ref, giab_ref):
    if not os.path.isfile(ref) or not os.path.isfile(ref + ".fai"):
        sys.exit(1)
if not os.path.isfile(grch38_dict) or os.path.getsize(grch38_dict) == 0:
    sys.exit(1)

manifest_entries = []
with open(manifest_path, "r", encoding="utf-8") as fh:
    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        want_sha, rel_path = line.split("\t", 1)
        full_path = os.path.join(out_dir, rel_path)
        if not os.path.isfile(full_path):
            sys.exit(1)
        manifest_entries.append((full_path, want_sha))

def verify_sha_entry(entry):
    full_path, want_sha = entry
    with open(full_path, "rb") as rf:
        if hasattr(hashlib, "file_digest"):
            got = hashlib.file_digest(rf, "sha256").hexdigest()
        else:
            h = hashlib.sha256()
            for chunk in iter(lambda: rf.read(1 << 22), b""):
                h.update(chunk)
            got = h.hexdigest()
    return got == want_sha

required_nonempty = [
    "umi/SRR6109255.tp53_raw.bam",
    "umi/SRR6109255.tp53_raw.bam.bai",
    "umi/SRR6109262.tp53_raw.bam",
    "umi/SRR6109262.tp53_raw.bam.bai",
    "umi/SRR6109255.tp53_duplex.bam",
    "umi/SRR6109255.tp53_duplex.bam.bai",
    "umi/SRR6109262.tp53_duplex.bam",
    "umi/SRR6109262.tp53_duplex.bam.bai",
    "umi/tp53_duplex.bed",
    "umi/SampleA_QGN1.raw.bam",
    "umi/SampleA_QGN1.raw.bam.bai",
    "umi/SampleB_QGN1.raw.bam",
    "umi/SampleB_QGN1.raw.bam.bai",
    "umi/SampleAC5_QGN1.raw.bam",
    "umi/SampleAC5_QGN1.raw.bam.bai",
    "umi/SampleA_QGN1.umi.bam",
    "umi/SampleA_QGN1.umi.bam.bai",
    "umi/SampleB_QGN1.umi.bam",
    "umi/SampleB_QGN1.umi.bam.bai",
    "umi/SampleAC5_QGN1.umi.bam",
    "umi/SampleAC5_QGN1.umi.bam.bai",
    "umi/qiaseq_spe_grch38.amp8.bed",
    "ffpe/FFX_IL_T_2h_1.slice.bam",
    "ffpe/FFX_IL_T_2h_1.slice.bam.bai",
    "ffpe/FFX_IL_N_2h_2.slice.bam",
    "ffpe/FFX_IL_N_2h_2.slice.bam.bai",
    "ffpe/FFX_IL_T_6h_1.slice.bam",
    "ffpe/FFX_IL_T_6h_1.slice.bam.bai",
    "ffpe/FFX_IL_N_6h_2.slice.bam",
    "ffpe/FFX_IL_N_6h_2.slice.bam.bai",
    "ffpe/FFX_IL_T_24h_1.slice.bam",
    "ffpe/FFX_IL_T_24h_1.slice.bam.bai",
    "ffpe/FFX_IL_N_24h_2.slice.bam",
    "ffpe/FFX_IL_N_24h_2.slice.bam.bai",
    "ffpe/SampleB_FFPE_ILM_24h.bam",
    "ffpe/SampleB_FFPE_ILM_24h.bam.bai",
    "ffpe/slices.bed",
    "ffpe/eval.bed",
    "hifi/HG002.hifi.chr20_10_11p5M.bam",
    "hifi/HG002.hifi.chr20_10_11p5M.bam.bai",
    "hifi/hg002_longread_chr20.bed",
    "hifi/eval.bed",
    "hifi/HG002.hifi.cmrg_chr20_45p898_45p913M.bam",
    "hifi/HG002.hifi.cmrg_chr20_45p898_45p913M.bam.bai",
    "hifi/hg002_cmrg_chr20.bed",
    "hifi/hg002_cmrg_eval.bed",
    "hifi/hg002_cmrg_truth.vcf.gz",
    "hifi/hg002_cmrg_truth.vcf.gz.tbi",
    "hifi/HG003.hifi.chr20_10_10p5M.bam",
    "hifi/HG003.hifi.chr20_10_10p5M.bam.bai",
    "hifi/hg003_hifi_chr20.bed",
    "hifi/hg003_eval.bed",
    "hifi/hg003_truth.vcf.gz",
    "hifi/hg003_truth.vcf.gz.tbi",
    "hifi/HG008-T.hifi.chr20_10_11p5M.bam",
    "hifi/HG008-T.hifi.chr20_10_11p5M.bam.bai",
    "hifi/HG008-N.hifi.chr20_10_11p5M.bam",
    "hifi/HG008-N.hifi.chr20_10_11p5M.bam.bai",
    "hifi/HG008-T.hifi.v06_sv_chr20.bam",
    "hifi/HG008-T.hifi.v06_sv_chr20.bam.bai",
    "hifi/HG008-N.hifi.v06_sv_chr20.bam",
    "hifi/HG008-N.hifi.v06_sv_chr20.bam.bai",
    "hifi/hg008_hifi_chr20.bed",
    "hifi/hg008_v04_eval.bed",
    "ont/HG008-T.ont.chr20_10_11p5M.bam",
    "ont/HG008-T.ont.chr20_10_11p5M.bam.bai",
    "ont/HG008-N.ont.chr20_10_11p5M.bam",
    "ont/HG008-N.ont.chr20_10_11p5M.bam.bai",
    "ont/HG002.ont_ul.chr20_10_11p5M.bam",
    "ont/HG002.ont_ul.chr20_10_11p5M.bam.bai",
    "ont/HG003.ont_ul.chr20_10_10p5M.bam",
    "ont/HG003.ont_ul.chr20_10_10p5M.bam.bai",
    "ont/HG008-T.ont.v06_sv_chr20.bam",
    "ont/HG008-T.ont.v06_sv_chr20.bam.bai",
    "ont/HG008-N.ont.v06_sv_chr20.bam",
    "ont/HG008-N.ont.v06_sv_chr20.bam.bai",
    "ont/hg008_ont_chr20.bed",
    "ont/hg008_v04_eval.bed",
    "ont/hg002_ont_ul_chr20.bed",
    "ont/hg002_eval.bed",
    "ont/hg003_ont_ul_chr20.bed",
    "ont/hg003_eval.bed",
    "ont/hg008_v06_sv_chr20.bed",
    "ont/hg008_v06_sv_eval.bed",
    "ont/hg008_v06_sv_truth.vcf.gz",
    "ont/hg008_v06_sv_truth.vcf.gz.tbi",
    "rnaseq/GM24385.star.chr20_slice.bam",
    "rnaseq/GM24385.star.chr20_slice.bam.bai",
    "rnaseq/GM26105.star.chr20_slice.bam",
    "rnaseq/GM26105.star.chr20_slice.bam.bai",
    "rnaseq/rnaseq_eval.bed",
    "rnaseq/near_splice_eval.bed",
]
for rel in required_nonempty:
    p = os.path.join(out_dir, rel)
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        sys.exit(1)

def check_bam_tags(args):
    rel_bam, req_tags = args
    bam_p = os.path.join(out_dir, rel_bam)
    proc = subprocess.Popen(
        ["samtools", "view", "-F", "2308", bam_p],
        stdout=subprocess.PIPE,
        text=True,
    )
    assert proc.stdout is not None
    found = False
    for idx, ln in enumerate(proc.stdout):
        if all(t in ln for t in req_tags):
            found = True
            break
        if idx >= 63:
            break
    proc.stdout.close()
    proc.terminate()
    proc.wait()
    return found

tag_checks = [
    ("umi/SRR6109255.tp53_duplex.bam", ("\tcD:i:", "\taD:i:", "\tbD:i:", "\tMI:Z:")),
    ("umi/SRR6109262.tp53_duplex.bam", ("\tcD:i:", "\taD:i:", "\tbD:i:", "\tMI:Z:")),
    ("umi/SampleA_QGN1.umi.bam", ("\tcD:i:", "\tMI:Z:")),
    ("umi/SampleB_QGN1.umi.bam", ("\tcD:i:", "\tMI:Z:")),
    ("umi/SampleAC5_QGN1.umi.bam", ("\tcD:i:", "\tMI:Z:")),
]
bams_to_check = [
    os.path.join(out_dir, r) for r in required_nonempty if r.endswith(".bam")
]

with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
    sha_futs = [ex.submit(verify_sha_entry, e) for e in manifest_entries]
    tag_futs = [ex.submit(check_bam_tags, tc) for tc in tag_checks]
    qc_fut = ex.submit(subprocess.call, ["samtools", "quickcheck", *bams_to_check])
    if qc_fut.result() != 0:
        sys.exit(1)
    if not all(f.result() for f in sha_futs):
        sys.exit(1)
    if not all(f.result() for f in tag_futs):
        sys.exit(1)

sys.exit(0)
PY
    then
        T1_MS="$(now_ms)"
        ELAPSED_MS=$(( T1_MS - T0_MS ))
        echo "[cached] v1.2.0 5-modality public cohorts verified at $OUT_DIR (${ELAPSED_MS} ms)"
        exit 0
    fi
fi

mkdir -p "$RAW_DIR" "$ENA_DIR" "$FASTQ_DIR" "$BAI_CACHE_DIR" \
         "$UMI_DIR" "$FFPE_DIR" "$HIFI_DIR" "$ONT_DIR" "$RNASEQ_DIR"

echo "================================================================================"
echo " Staging v1.2.0 5-Modality Real Public Sequencing Cohorts (Modalities 13-17)"
echo " Destination: $OUT_DIR"
echo "================================================================================"

# -----------------------------------------------------------------------------
# Step 0: Reference Verification (GRCh38.d1.vd1.fa + .dict + BWA & GRCh38_GIABv3.fa)
# -----------------------------------------------------------------------------
echo "[0/6] Verifying on-disk GRCh38.d1.vd1.fa (.dict) and GRCh38_GIABv3.fa references..."
for _ext in "" ".fai" ".amb" ".ann" ".bwt" ".pac" ".sa"; do
    if [ ! -s "${GRCH38_REF}${_ext}" ]; then
        echo "ERROR: missing required reference file ${GRCH38_REF}${_ext}" >&2
        exit 1
    fi
done
if [ ! -s "${GRCH38_REF%.fa}.dict" ]; then
    echo "  [generating] $(basename "${GRCH38_REF%.fa}.dict") via samtools dict..."
    samtools dict "$GRCH38_REF" -o "${GRCH38_REF%.fa}.dict"
fi
for _ext in "" ".fai"; do
    if [ ! -s "${GIAB_REF}${_ext}" ]; then
        echo "ERROR: missing required reference file ${GIAB_REF}${_ext}" >&2
        exit 1
    fi
done
unset _ext

CHR17_LEN="$(awk '$1 == "chr17" {print $2; exit}' "${GRCH38_REF}.fai")"
CHR20_LEN="$(awk '$1 == "chr20" {print $2; exit}' "${GIAB_REF}.fai")"
if [ "$CHR17_LEN" != "83257441" ] || [ "$CHR20_LEN" != "64444167" ]; then
    echo "ERROR: unexpected GRCh38 contig lengths (chr17=$CHR17_LEN, chr20=$CHR20_LEN)" >&2
    exit 1
fi

stage_ena_full_fastq() {
    local url="$1"
    local want_sha="$2"
    local dest="$3"
    local want_size="${4:-}"
    if [ -f "$dest" ] && [ "$(portable_sha256 "$dest")" = "$want_sha" ]; then
        echo "  [verified] $(basename "$dest")"
        return 0
    fi
    if stage_verified_sha256 "$url" "$want_sha" "$dest"; then
        echo "  [downloaded] $(basename "$dest")"
        return 0
    fi
    if [ -z "$want_size" ]; then
        return 1
    fi
    echo "  [retrying via 4-worker Byte-Range] $(basename "$dest") (${want_size} bytes)..."
    python3 - "$url" "$want_sha" "$dest" "$want_size" <<'PY'
import concurrent.futures, hashlib, os, shutil, subprocess, sys, time

https_url, want_sha, dest, want_size_s = sys.argv[1:5]
want_size = int(want_size_s)
ftp_url = https_url.replace("https://", "ftp://", 1)
curl_bin = shutil.which("curl") or ("/usr/bin/curl" if os.path.isfile("/usr/bin/curl") else "curl")
chunk_sz = 8 * 1024 * 1024
cdir = os.path.join(os.path.dirname(dest), f".chunks_{os.path.basename(dest)}")
os.makedirs(cdir, exist_ok=True)
n_chunks = (want_size + chunk_sz - 1) // chunk_sz
tasks = [
    (i, i * chunk_sz, min(want_size - 1, (i + 1) * chunk_sz - 1), os.path.join(cdir, f"{i:04d}.bin"))
    for i in range(n_chunks)
]

def fetch_one(t):
    idx, s, e, p = t
    wlen = e - s + 1
    if os.path.isfile(p) and os.path.getsize(p) == wlen:
        return idx
    tmp = p + ".tmp"
    for att in range(12):
        u = https_url if att % 2 == 0 else ftp_url
        rc = subprocess.call([
            curl_bin, "-fsSL", "--http1.1", "--connect-timeout", "20",
            "--speed-time", "30", "--speed-limit", "10240",
            "-r", f"{s}-{e}", "-o", tmp, u
        ])
        if rc == 0 and os.path.isfile(tmp) and os.path.getsize(tmp) == wlen:
            os.replace(tmp, p)
            return idx
        try:
            os.remove(tmp)
        except OSError:
            pass
        time.sleep(min(2 * (att + 1), 10))
    raise RuntimeError(f"Failed Byte-Range chunk {idx} ({s}-{e}) for {https_url}")

with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
    list(ex.map(fetch_one, tasks))

part = dest + ".part"
h = hashlib.sha256()
with open(part, "wb") as out:
    for _, _, _, p in tasks:
        with open(p, "rb") as cf:
            data = cf.read()
            h.update(data)
            out.write(data)
if h.hexdigest() != want_sha:
    os.remove(part)
    raise RuntimeError(f"SHA-256 mismatch for {dest}: got={h.hexdigest()} want={want_sha}")
os.replace(part, dest)
shutil.rmtree(cdir, ignore_errors=True)
PY
}

fetch_ena_range_one() {
    local url="$1"
    local end_byte="$2"
    local want_sha="$3"
    local dest="$4"
    local want_len=$(( end_byte + 1 ))
    if [ -f "$dest" ] && [ "$(portable_sha256 "$dest")" = "$want_sha" ]; then
        return 0
    fi
    local part="${dest}.part"
    rm -f "$part"
    echo "  [downloading] $(basename "$dest") (bytes 0-${end_byte})..."
    if ! curl -fsSL --retry 5 --retry-delay 5 -r "0-${end_byte}" -o "$part" "$url"; then
        rm -f "$part"
        echo "ERROR: ENA range download failed for $url" >&2
        return 1
    fi
    local got_len got_sha
    got_len="$(portable_filesize "$part")"
    got_sha="$(portable_sha256 "$part")"
    if [ "$got_len" != "$want_len" ] || [ "$got_sha" != "$want_sha" ]; then
        rm -f "$part"
        echo "ERROR: ENA range verification failed for $(basename "$dest") (len=$got_len want=$want_len, sha=$got_sha want=$want_sha)" >&2
        return 1
    fi
    mv -f "$part" "$dest"
}

reuse_or_fetch_range() {
    local wave4_cand="$1"
    local url="$2"
    local end_byte="$3"
    local want_sha="$4"
    local dest="$5"
    if [ -f "$dest" ] && [ "$(portable_sha256 "$dest")" = "$want_sha" ]; then
        echo "  [verified] $(basename "$dest")"
        return 0
    fi
    if [ -f "$wave4_cand" ] && [ "$(portable_sha256 "$wave4_cand")" = "$want_sha" ]; then
        ln -f "$wave4_cand" "$dest" 2>/dev/null || cp -f "$wave4_cand" "$dest"
        echo "  [reused wave4] $(basename "$dest")"
        return 0
    fi
    fetch_ena_range_one "$url" "$end_byte" "$want_sha" "$dest"
}

# -----------------------------------------------------------------------------
# Modality 13: Real Clinical Duplex & Simplex UMI via fgumi 0.9.0 (v120/umi/)
# -----------------------------------------------------------------------------
echo "[1/6] Staging Modality 13 — fgumi 0.9.0 Duplex-Seq (PRJNA412416 PF1 & B7 TP53) & QIAseq V3 SPE Simplex UMI..."

rm -f "$UMI_DIR"/SRR6109273.tp53_* "$ENA_DIR"/SRR6109273_*.fastq.gz

SRR6109255_R1_SHA="097a4f908ba623bc1406cd47e8055066475cc6c8c0b3cd84b09398970d326d2a"
SRR6109255_R2_SHA="39aad574a95f4a0ec54346598efd153ba3e2350c56879bdb8c35545f39ce601b"
SRR6109262_R1_SHA="31a273f4753801e81b2de753ee05bce27e88eb6dbf511b01da3861f40ea0d5de"
SRR6109262_R2_SHA="287f764634132735c9a0bee34c0a247bebd6ee6e385cc19b18db116cdedb5791"

stage_ena_full_fastq \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR610/005/SRR6109255/SRR6109255_1.fastq.gz" \
    "$SRR6109255_R1_SHA" "$ENA_DIR/SRR6109255_1.fastq.gz" "120046284"
stage_ena_full_fastq \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR610/005/SRR6109255/SRR6109255_2.fastq.gz" \
    "$SRR6109255_R2_SHA" "$ENA_DIR/SRR6109255_2.fastq.gz" "156022473"
stage_ena_full_fastq \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR610/002/SRR6109262/SRR6109262_1.fastq.gz" \
    "$SRR6109262_R1_SHA" "$ENA_DIR/SRR6109262_1.fastq.gz" "265594802"
stage_ena_full_fastq \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR610/002/SRR6109262/SRR6109262_2.fastq.gz" \
    "$SRR6109262_R2_SHA" "$ENA_DIR/SRR6109262_2.fastq.gz" "352147547"

SRR13224707_R1_SHA="d99a6bf10e49bafe9b0b79d410ac21bd4a7ee4775d6bfbcedacf6d41bfd178d3"
SRR13224707_R2_SHA="ba3b2937b99ef122de16ee6b452d36629086757a4dad6ec5966733600be72135"
SRR13224695_R1_SHA="e31d932f49844af5a0da3984060d544fc22663d4331497ec425a53f8e71540fd"
SRR13224695_2_SHA="a7b2b561888246dfe4b00e7dffb105e9899ab3acfa340d43a4f288bd3c27590d"
SRR13224675_R1_SHA="02e5187d566f8f9c7741540d40c589137c7e810820bdf2e2cbf34e30a2a0f698"
SRR13224675_R2_SHA="3fa014156fd03b3c9f468f198355092c32afcb937fed0e6fd40cea1077887d7a"

WAVE4_ENA_DIR="$G4_DIR/wave4/raw/ena"
reuse_or_fetch_range \
    "$WAVE4_ENA_DIR/SRR13224707_1.range_0_8388607.fastq.gz" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR132/007/SRR13224707/SRR13224707_1.fastq.gz" \
    "8388607" "$SRR13224707_R1_SHA" "$ENA_DIR/SRR13224707_1.range_0_8388607.fastq.gz"
reuse_or_fetch_range \
    "$WAVE4_ENA_DIR/SRR13224707_2.range_0_10485759.fastq.gz" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR132/007/SRR13224707/SRR13224707_2.fastq.gz" \
    "10485759" "$SRR13224707_R2_SHA" "$ENA_DIR/SRR13224707_2.range_0_10485759.fastq.gz"
reuse_or_fetch_range \
    "$WAVE4_ENA_DIR/SRR13224695_1.range_0_8388607.fastq.gz" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR132/095/SRR13224695/SRR13224695_1.fastq.gz" \
    "8388607" "$SRR13224695_R1_SHA" "$ENA_DIR/SRR13224695_1.range_0_8388607.fastq.gz"
reuse_or_fetch_range \
    "$WAVE4_ENA_DIR/SRR13224695_2.range_0_10485759.fastq.gz" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR132/095/SRR13224695/SRR13224695_2.fastq.gz" \
    "10485759" "$SRR13224695_2_SHA" "$ENA_DIR/SRR13224695_2.range_0_10485759.fastq.gz"
reuse_or_fetch_range \
    "$WAVE4_ENA_DIR/SRR13224675_1.range_0_8388607.fastq.gz" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR132/075/SRR13224675/SRR13224675_1.fastq.gz" \
    "8388607" "$SRR13224675_R1_SHA" "$ENA_DIR/SRR13224675_1.range_0_8388607.fastq.gz"
reuse_or_fetch_range \
    "$WAVE4_ENA_DIR/SRR13224675_2.range_0_10485759.fastq.gz" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR132/075/SRR13224675/SRR13224675_2.fastq.gz" \
    "10485759" "$SRR13224675_R2_SHA" "$ENA_DIR/SRR13224675_2.range_0_10485759.fastq.gz"

bam_has_tags() {
    local bam_p="$1"
    shift
    python3 - "$bam_p" "$@" <<'PY'
import subprocess, sys
bam_p = sys.argv[1]
req = sys.argv[2:]
proc = subprocess.Popen(["samtools", "view", "-F", "2308", bam_p], stdout=subprocess.PIPE, text=True)
assert proc.stdout is not None
ok = False
for idx, ln in enumerate(proc.stdout):
    if all(t in ln for t in req):
        ok = True
        break
    if idx >= 63:
        break
proc.stdout.close()
proc.terminate()
proc.wait()
sys.exit(0 if ok else 1)
PY
}

stage_duplex_fgumi_sample() {
    local sample="$1"
    local library="$2"
    local r1_gz="$3"
    local r2_gz="$4"
    local raw_bam="$UMI_DIR/${sample}.tp53_raw.bam"
    local out_bam="$UMI_DIR/${sample}.tp53_duplex.bam"
    local wdir="$FASTQ_DIR/fgumi_${sample}"

    if [ "${FORCE_RESTAGE:-0}" != "1" ] \
       && [ -s "$raw_bam" ] && [ -s "${raw_bam}.bai" ] \
       && [ -s "$out_bam" ] && [ -s "${out_bam}.bai" ] \
       && samtools quickcheck "$raw_bam" "$out_bam" 2>/dev/null \
       && bam_has_tags "$out_bam" $'\tcD:i:' $'\taD:i:' $'\tbD:i:' $'\tMI:Z:'; then
        rm -rf "$wdir"
        echo "  [cached] $(basename "$out_bam") & $(basename "$raw_bam")"
        return 0
    fi

    echo "  [fgumi 0.9.0 duplex consensus] ${sample} (${library}) -> $(basename "$out_bam") + $(basename "$raw_bam")..."
    rm -rf "$wdir"
    mkdir -p "$wdir"

    fgumi extract --threads 4 --deadlock-timeout 600 \
        --inputs "$r1_gz" "$r2_gz" \
        --read-structures 10M1S+T 10M1S+T \
        --output "$wdir/unmapped.bam" \
        --sample "$sample" --library "$library"

    fgumi fastq --deadlock-timeout 600 -i "$wdir/unmapped.bam" -o /dev/stdout \
        | bwa mem -v 1 -t 4 -p -K 150000000 -Y "$GRCH38_REF" - \
        | fgumi zipper --deadlock-timeout 600 -i /dev/stdin -u "$wdir/unmapped.bam" -r "$GRCH38_REF" -o "$wdir/mapped.bam"
    rm -f "$wdir/unmapped.bam"

    samtools sort -@ 4 -o "$wdir/raw.sorted.bam" "$wdir/mapped.bam"
    samtools index -@ 4 "$wdir/raw.sorted.bam"
    samtools view -@ 4 -b "$wdir/raw.sorted.bam" "chr17:7660000-7690000" > "${raw_bam}.tmp"
    rm -f "$wdir/raw.sorted.bam" "$wdir/raw.sorted.bam.bai"
    mv -f "${raw_bam}.tmp" "$raw_bam"
    samtools index -@ 4 "$raw_bam"
    samtools quickcheck "$raw_bam"

    fgumi sort --threads 4 --deadlock-timeout 600 -i "$wdir/mapped.bam" -o "$wdir/tc.bam" --order template-coordinate
    rm -f "$wdir/mapped.bam"

    fgumi group --threads 4 --deadlock-timeout 600 -i "$wdir/tc.bam" -o "$wdir/grouped.bam" --strategy paired
    rm -f "$wdir/tc.bam"

    fgumi duplex --threads 4 --deadlock-timeout 600 -i "$wdir/grouped.bam" -o "$wdir/cons.unmapped.bam" --min-reads 1
    rm -f "$wdir/grouped.bam"

    fgumi fastq --deadlock-timeout 600 -i "$wdir/cons.unmapped.bam" -o /dev/stdout \
        | bwa mem -v 1 -t 4 -p -K 150000000 -Y "$GRCH38_REF" - \
        | fgumi zipper --deadlock-timeout 600 -i /dev/stdin -u "$wdir/cons.unmapped.bam" -r "$GRCH38_REF" -o "$wdir/cons.mapped.bam"
    rm -f "$wdir/cons.unmapped.bam"

    fgumi filter --threads 4 --deadlock-timeout 600 \
        -i "$wdir/cons.mapped.bam" -o "$wdir/cons.filt.bam" -r "$GRCH38_REF" \
        --min-reads 2,1,1 --max-base-error-rate 0.05 --min-base-quality 30 \
        --require-single-strand-agreement true --reverse-per-base-tags
    rm -f "$wdir/cons.mapped.bam"

    samtools sort -@ 4 -o "$wdir/cons.sorted.bam" "$wdir/cons.filt.bam"
    samtools index -@ 4 "$wdir/cons.sorted.bam"
    samtools view -@ 4 -b "$wdir/cons.sorted.bam" "chr17:7660000-7690000" > "${out_bam}.tmp"
    rm -rf "$wdir"
    mv -f "${out_bam}.tmp" "$out_bam"
    samtools index -@ 4 "$out_bam"
    samtools quickcheck "$out_bam"
}

stage_duplex_fgumi_sample "SRR6109255" "PF1" "$ENA_DIR/SRR6109255_1.fastq.gz" "$ENA_DIR/SRR6109255_2.fastq.gz"
stage_duplex_fgumi_sample "SRR6109262" "B7" "$ENA_DIR/SRR6109262_1.fastq.gz" "$ENA_DIR/SRR6109262_2.fastq.gz"

# Generate deterministic tp53_duplex.bed covering CRISPR-DS TP53 chr17 capture intervals
# and verify fgumi 0.9.0 duplex consensus BAMs (PF1 & B7: cD, aD, bD, MI, N-masked consensus reads).
python3 - "$UMI_DIR/SRR6109255.tp53_raw.bam" "$UMI_DIR/SRR6109255.tp53_duplex.bam" "$UMI_DIR/SRR6109262.tp53_duplex.bam" "$UMI_DIR/tp53_duplex.bed" <<'PY'
import re, subprocess, sys
from collections import Counter

raw_bam, pf1_dup, b7_dup, bed_out = sys.argv[1:5]
cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")

def aligned_len(cigar):
    return sum(int(n) for n, op in cigar_re.findall(cigar) if op in "MDN=X")

cov = Counter()
proc = subprocess.Popen(
    ["samtools", "view", "-F", "2316", raw_bam, "chr17:7655000-7695000"],
    stdout=subprocess.PIPE,
    text=True,
)
assert proc.stdout is not None
for line in proc.stdout:
    f = line.rstrip("\n").split("\t")
    pos0 = int(f[3]) - 1
    end0 = pos0 + aligned_len(f[5])
    for b in range(pos0 // 10, (end0 // 10) + 1):
        cov[b] += 1
if proc.wait() != 0:
    raise RuntimeError(f"samtools view failed on {raw_bam}")

bins = sorted(b for b, dp in cov.items() if dp >= 50)
intervals = []
for b in bins:
    s, e = b * 10, (b + 1) * 10
    if intervals and s <= intervals[-1][1] + 50:
        intervals[-1][1] = max(intervals[-1][1], e)
    else:
        intervals.append([s, e])

intervals = [iv for iv in intervals if (iv[1] - iv[0]) >= 80]
if not intervals:
    raise RuntimeError("No high-depth TP53 intervals found in SRR6109255.tp53_raw.bam")

with open(bed_out, "w", encoding="utf-8") as out:
    for idx, (s, e) in enumerate(intervals, 1):
        out.write(f"chr17\t{s}\t{e}\tTP53_DS_{idx}\n")

def stats_duplex(bam_p):
    tot = full_tags = n_masked = 0
    for ln in subprocess.check_output(["samtools", "view", "-F", "2308", "-L", bed_out, bam_p], text=True).splitlines():
        tot += 1
        f = ln.split("\t")
        if all(t in ln for t in ("\tcD:i:", "\taD:i:", "\tbD:i:", "\tMI:Z:")):
            full_tags += 1
        if "N" in f[9]:
            n_masked += 1
    return tot, full_tags, n_masked

pf1_tot, pf1_tags, pf1_n = stats_duplex(pf1_dup)
b7_tot, b7_tags, b7_n = stats_duplex(b7_dup)
if pf1_tot < 5000 or pf1_tags != pf1_tot or pf1_n < 1000 or b7_tot < 5000 or b7_tags != b7_tot:
    raise RuntimeError(
        f"fgumi duplex validation failed: PF1=({pf1_tot},{pf1_tags},{pf1_n}) B7=({b7_tot},{b7_tags},{b7_n})"
    )
print(
    f"    TP53 fgumi 0.9.0 Duplex-Seq verified: {len(intervals)} capture intervals, "
    f"PF1 duplex_reads={pf1_tot} (N-masked={pf1_n}), B7 duplex_reads={b7_tot} (N-masked={b7_n})"
)
PY

stage_qiaseq_simplex_fgumi() {
    local sample="$1"
    local library="$2"
    local r1_gz="$3"
    local r2_gz="$4"
    local raw_bam="$UMI_DIR/${sample}.raw.bam"
    local out_bam="$UMI_DIR/${sample}.umi.bam"
    local wdir="$FASTQ_DIR/fgumi_${sample}"

    if [ "${FORCE_RESTAGE:-0}" != "1" ] \
       && [ -s "$raw_bam" ] && [ -s "${raw_bam}.bai" ] \
       && [ -s "$out_bam" ] && [ -s "${out_bam}.bai" ] \
       && samtools quickcheck "$raw_bam" "$out_bam" 2>/dev/null \
       && bam_has_tags "$out_bam" $'\tcD:i:' $'\tMI:Z:'; then
        rm -rf "$wdir"
        echo "  [cached] $(basename "$out_bam") & $(basename "$raw_bam")"
        return 0
    fi

    echo "  [fgumi 0.9.0 QIAseq simplex consensus] ${sample} -> $(basename "$out_bam") + $(basename "$raw_bam")..."
    rm -rf "$wdir"
    mkdir -p "$wdir"
    python3 - "$sample" "$r1_gz" "$r2_gz" "$wdir/R1.fq" "$wdir/R2.fq" <<'PY'
import sys, zlib

sample, r1_gz, r2_gz, fq1_out, fq2_out = sys.argv[1:6]

def read_partial_fastq_gz(path):
    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    with open(path, "rb") as fh:
        raw = fh.read()
    text = dec.decompress(raw).decode("ascii", errors="replace")
    lines = text.splitlines()
    if not text.endswith("\n") and lines:
        lines = lines[:-1]
    n_recs = len(lines) // 4
    recs = []
    for i in range(n_recs):
        h, s, plus, q = lines[4 * i : 4 * i + 4]
        if not h.startswith("@") or not plus.startswith("+") or len(s) != len(q):
            break
        qname = h[1:].split()[0].split("/")[0]
        recs.append((qname, s, q))
    return recs

r1 = read_partial_fastq_gz(r1_gz)
r2 = read_partial_fastq_gz(r2_gz)
k = min(len(r1), len(r2))
if k < 20000:
    raise RuntimeError(f"{sample}: too few synced read pairs ({k})")

motif = "ATTGGAGTCCT"
exact_hits = 0
hd_le2_hits = 0
kept = 0
with open(fq1_out, "w", encoding="ascii") as out1, open(fq2_out, "w", encoding="ascii") as out2:
    for i in range(k):
        qn1, s1, q1 = r1[i]
        qn2, s2, q2 = r2[i]
        if qn1 != qn2:
            raise RuntimeError(f"{sample}: R1/R2 QNAME mismatch at record {i}: {qn1} != {qn2}")
        if len(s1) < 24 or len(s2) < 35:
            continue
        seg = s2[12:23].upper()
        hd = sum(1 for a, b in zip(seg, motif) if a != b)
        if hd == 0:
            exact_hits += 1
        if hd <= 2:
            hd_le2_hits += 1
        out1.write(f"@{qn1}\n{s1}\n+\n{q1}\n")
        out2.write(f"@{qn2}\n{s2}\n+\n{q2}\n")
        kept += 1

if exact_hits < 500 or hd_le2_hits < 15000:
    raise RuntimeError(
        f"{sample}: QIAseq V3 5' R2 ATTGGAGTCCT motif check failed (exact={exact_hits}, hd<=2={hd_le2_hits})"
    )
print(f"    {sample}: {kept}/{k} synced raw QIAseq pairs prepared (motif exact={exact_hits}, hd<=2={hd_le2_hits})")
PY

    fgumi extract --threads 4 --deadlock-timeout 600 \
        --inputs "$wdir/R1.fq" "$wdir/R2.fq" \
        --read-structures +T 12M11S+T \
        --output "$wdir/unmapped.bam" \
        --sample "$sample" --library "$library"
    rm -f "$wdir/R1.fq" "$wdir/R2.fq"

    fgumi fastq --deadlock-timeout 600 -i "$wdir/unmapped.bam" -o /dev/stdout \
        | bwa mem -v 1 -t 4 -p -K 150000000 -Y "$GRCH38_REF" - \
        | fgumi zipper --deadlock-timeout 600 -i /dev/stdin -u "$wdir/unmapped.bam" -r "$GRCH38_REF" -o "$wdir/mapped.bam"
    rm -f "$wdir/unmapped.bam"

    samtools sort -@ 4 -o "${raw_bam}.tmp" "$wdir/mapped.bam"
    mv -f "${raw_bam}.tmp" "$raw_bam"
    samtools index -@ 4 "$raw_bam"
    samtools quickcheck "$raw_bam"

    fgumi sort --threads 4 --deadlock-timeout 600 -i "$wdir/mapped.bam" -o "$wdir/tc.bam" --order template-coordinate
    rm -f "$wdir/mapped.bam"

    fgumi group --threads 4 --deadlock-timeout 600 -i "$wdir/tc.bam" -o "$wdir/grouped.bam" --strategy adjacency
    rm -f "$wdir/tc.bam"

    fgumi simplex --threads 4 --deadlock-timeout 600 -i "$wdir/grouped.bam" -o "$wdir/cons.unmapped.bam" --min-reads 1
    rm -f "$wdir/grouped.bam"

    fgumi fastq --deadlock-timeout 600 -i "$wdir/cons.unmapped.bam" -o /dev/stdout \
        | bwa mem -v 1 -t 4 -p -K 150000000 -Y "$GRCH38_REF" - \
        | fgumi zipper --deadlock-timeout 600 -i /dev/stdin -u "$wdir/cons.unmapped.bam" -r "$GRCH38_REF" -o "$wdir/cons.mapped.bam"
    rm -f "$wdir/cons.unmapped.bam"

    fgumi filter --threads 4 --deadlock-timeout 600 \
        -i "$wdir/cons.mapped.bam" -o "$wdir/cons.filt.bam" -r "$GRCH38_REF" \
        --min-reads 1 --reverse-per-base-tags

    samtools sort -@ 4 -o "${out_bam}.tmp" "$wdir/cons.filt.bam"
    rm -rf "$wdir"
    mv -f "${out_bam}.tmp" "$out_bam"
    samtools index -@ 4 "$out_bam"
    samtools quickcheck "$out_bam"
}

stage_qiaseq_simplex_fgumi "SampleA_QGN1" "SRR13224707_QGN1" \
    "$ENA_DIR/SRR13224707_1.range_0_8388607.fastq.gz" \
    "$ENA_DIR/SRR13224707_2.range_0_10485759.fastq.gz"
stage_qiaseq_simplex_fgumi "SampleB_QGN1" "SRR13224695_QGN1" \
    "$ENA_DIR/SRR13224695_1.range_0_8388607.fastq.gz" \
    "$ENA_DIR/SRR13224695_2.range_0_10485759.fastq.gz"
stage_qiaseq_simplex_fgumi "SampleAC5_QGN1" "SRR13224675_QGN1" \
    "$ENA_DIR/SRR13224675_1.range_0_8388607.fastq.gz" \
    "$ENA_DIR/SRR13224675_2.range_0_10485759.fastq.gz"

WAVE4_QGN_BED="$G4_DIR/wave4/beds/qiaseq_spe_grch38.amp8.bed"
if [ -s "$WAVE4_QGN_BED" ]; then
    cp -f "$WAVE4_QGN_BED" "$UMI_DIR/qiaseq_spe_grch38.amp8.bed"
elif [ ! -s "$UMI_DIR/qiaseq_spe_grch38.amp8.bed" ]; then
    DATA_DIR="$G4_DIR" bash "$ROOT_DIR/harness/get_wave4_public_slices.sh"
    cp -f "$WAVE4_QGN_BED" "$UMI_DIR/qiaseq_spe_grch38.amp8.bed"
fi

python3 - "$UMI_DIR/SampleAC5_QGN1.umi.bam" "$UMI_DIR/qiaseq_spe_grch38.amp8.bed" <<'PY'
import subprocess, sys

bam_path, bed_path = sys.argv[1:3]
cd_mi_reads = sum(
    1
    for ln in subprocess.check_output(
        ["samtools", "view", "-F", "2308", "-L", bed_path, bam_path], text=True
    ).splitlines()
    if "\tcD:i:" in ln and "\tMI:Z:" in ln
)
if cd_mi_reads < 2000:
    raise RuntimeError(f"Expected >= 2000 on-target cD:i:/MI:Z: consensus reads in {bam_path}, got {cd_mi_reads}")
print(f"    QIAseq SPE fgumi 0.9.0 Simplex UMI verified: {cd_mi_reads} on-target cD:i:/MI:Z: consensus alignments on amp8 BED")
PY

# -----------------------------------------------------------------------------
# Modality 14: Official FDA SEQC2 2h/6h/24h Formalin-Fixed (FFPE) WES (v120/ffpe/)
# Citation: Xiao et al., Nat. Biotechnol. 2021 (doi:10.1038/s41587-021-00994-5)
# -----------------------------------------------------------------------------
echo "[2/6] Staging Modality 14 — FDA SEQC2 2h/6h/24h FFPE WES (FFX_IL_T/N_{2h,6h,24h}) + PRJNA730887..."

if [ -s "$G4_DIR/seqc2/slices.bed" ]; then
    cp -f "$G4_DIR/seqc2/slices.bed" "$FFPE_DIR/slices.bed"
else
    cat > "$FFPE_DIR/slices.bed" <<'EOF'
chr11	6400000	6459439	slice_1_5
chr12	6849641	7203823	slice_2_6
chr17	74747665	74952140	slice_3_5
chr17	81901392	82317017	slice_4_5
chr22	50176151	50461629	slice_5_5
chr7	150794288	151367935	slice_6_5
chr9	136993919	137591440	slice_7_10
EOF
fi

FFX_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/FFX"
FFX_T_2H_BAI_SHA="16a872b8214407a75d00a6a1238e53721c588802f7dcacf3a2e394ff53c4f601"
FFX_N_2H_BAI_SHA="717f2b68b16b9882257b6b1dd0dc5baa51a05f87ee7ed0d471e0f8ec7a0bd8fc"
FFX_T_6H_BAI_SHA="3eed373837533fa5bcdf73de0d78cfb69107f1c5c05d65c724f513a2812299af"
FFX_N_6H_BAI_SHA="b551bcb0cd727d4092512544351cef717c0fd14070966cee251ed0299e16cca3"
FFX_T_BAI_SHA="530c232d5fc7936ad25e33c8bcc91ee6f81b5c569c16e0f413f90d30ea032182"
FFX_N_BAI_SHA="ff30ebcd9943ddf4dffaeb9a9c0a2e93121e69f02f2c3f49b1f3ad7cf5ecc7e9"

stream_verified_bam_slice --bed "$FFPE_DIR/slices.bed" --threads 4 \
    "SEQC2_FFX_IL_T_2h_1" \
    "$FFX_BASE/FFX_IL_T_2h_1.bwa.dedup.bam" \
    "$FFX_BASE/FFX_IL_T_2h_1.bwa.dedup.bai" \
    "$FFX_T_2H_BAI_SHA" \
    "$BAI_CACHE_DIR/FFX_IL_T_2h_1.bwa.dedup.bai" \
    "" "$FFPE_DIR/FFX_IL_T_2h_1.slice.bam"

stream_verified_bam_slice --bed "$FFPE_DIR/slices.bed" --threads 4 \
    "SEQC2_FFX_IL_N_2h_2" \
    "$FFX_BASE/FFX_IL_N_2h_2.bwa.dedup.bam" \
    "$FFX_BASE/FFX_IL_N_2h_2.bwa.dedup.bai" \
    "$FFX_N_2H_BAI_SHA" \
    "$BAI_CACHE_DIR/FFX_IL_N_2h_2.bwa.dedup.bai" \
    "" "$FFPE_DIR/FFX_IL_N_2h_2.slice.bam"

stream_verified_bam_slice --bed "$FFPE_DIR/slices.bed" --threads 4 \
    "SEQC2_FFX_IL_T_6h_1" \
    "$FFX_BASE/FFX_IL_T_6h_1.bwa.dedup.bam" \
    "$FFX_BASE/FFX_IL_T_6h_1.bwa.dedup.bai" \
    "$FFX_T_6H_BAI_SHA" \
    "$BAI_CACHE_DIR/FFX_IL_T_6h_1.bwa.dedup.bai" \
    "" "$FFPE_DIR/FFX_IL_T_6h_1.slice.bam"

stream_verified_bam_slice --bed "$FFPE_DIR/slices.bed" --threads 4 \
    "SEQC2_FFX_IL_N_6h_2" \
    "$FFX_BASE/FFX_IL_N_6h_2.bwa.dedup.bam" \
    "$FFX_BASE/FFX_IL_N_6h_2.bwa.dedup.bai" \
    "$FFX_N_6H_BAI_SHA" \
    "$BAI_CACHE_DIR/FFX_IL_N_6h_2.bwa.dedup.bai" \
    "" "$FFPE_DIR/FFX_IL_N_6h_2.slice.bam"

stream_verified_bam_slice --bed "$FFPE_DIR/slices.bed" --threads 4 \
    "SEQC2_FFX_IL_T_24h_1" \
    "$FFX_BASE/FFX_IL_T_24h_1.bwa.dedup.bam" \
    "$FFX_BASE/FFX_IL_T_24h_1.bwa.dedup.bai" \
    "$FFX_T_BAI_SHA" \
    "$BAI_CACHE_DIR/FFX_IL_T_24h_1.bwa.dedup.bai" \
    "" "$FFPE_DIR/FFX_IL_T_24h_1.slice.bam"

stream_verified_bam_slice --bed "$FFPE_DIR/slices.bed" --threads 4 \
    "SEQC2_FFX_IL_N_24h_2" \
    "$FFX_BASE/FFX_IL_N_24h_2.bwa.dedup.bam" \
    "$FFX_BASE/FFX_IL_N_24h_2.bwa.dedup.bai" \
    "$FFX_N_BAI_SHA" \
    "$BAI_CACHE_DIR/FFX_IL_N_24h_2.bwa.dedup.bai" \
    "" "$FFPE_DIR/FFX_IL_N_24h_2.slice.bam"

# Also stage PRJNA730887 SRR15202213 24h FFPE Illumina Oncopanel SampleB slice
SRR15202213_R1_SHA="f6cf773a7e0673cce1efe2cc02cb13f405d61095585af125d28934b8c1fcd69a"
SRR15202213_R2_SHA="8b1ed9ffe9e5318876ad43d69e5f2035f8df48b40d6d99f879a5d75a04b8df21"
fetch_ena_range_one \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR152/013/SRR15202213/SRR15202213_1.fastq.gz" \
    "8388607" "$SRR15202213_R1_SHA" "$ENA_DIR/SRR15202213_1.range_0_8388607.fastq.gz"
fetch_ena_range_one \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR152/013/SRR15202213/SRR15202213_2.fastq.gz" \
    "8388607" "$SRR15202213_R2_SHA" "$ENA_DIR/SRR15202213_2.range_0_8388607.fastq.gz"

FFPE_ILM_BAM="$FFPE_DIR/SampleB_FFPE_ILM_24h.bam"
if [ "${FORCE_RESTAGE:-0}" != "1" ] && [ -s "$FFPE_ILM_BAM" ] && [ -s "${FFPE_ILM_BAM}.bai" ] && samtools quickcheck "$FFPE_ILM_BAM" 2>/dev/null; then
    echo "  [cached] $(basename "$FFPE_ILM_BAM")"
else
    echo "  [aligning] SampleB_FFPE_ILM_24h (SRR15202213) -> $(basename "$FFPE_ILM_BAM")..."
    python3 - \
        "$ENA_DIR/SRR15202213_1.range_0_8388607.fastq.gz" \
        "$ENA_DIR/SRR15202213_2.range_0_8388607.fastq.gz" \
        "$FASTQ_DIR/SampleB_FFPE_R1.fastq" \
        "$FASTQ_DIR/SampleB_FFPE_R2.fastq" <<'PY'
import sys, zlib

r1_gz, r2_gz, fq1_out, fq2_out = sys.argv[1:5]

def read_partial_fastq_gz(path):
    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    with open(path, "rb") as fh:
        raw = fh.read()
    text = dec.decompress(raw).decode("ascii", errors="replace")
    lines = text.splitlines()
    if not text.endswith("\n") and lines:
        lines = lines[:-1]
    n_recs = len(lines) // 4
    recs = []
    for i in range(n_recs):
        h, s, plus, q = lines[4 * i : 4 * i + 4]
        if not h.startswith("@") or not plus.startswith("+") or len(s) != len(q):
            break
        qname = h[1:].split()[0].split("/")[0]
        recs.append((qname, s, q))
    return recs

r1 = read_partial_fastq_gz(r1_gz)
r2 = read_partial_fastq_gz(r2_gz)
k = min(len(r1), len(r2))
if k < 20000:
    raise RuntimeError(f"SRR15202213: too few synced read pairs ({k})")
with open(fq1_out, "w", encoding="ascii") as out1, open(fq2_out, "w", encoding="ascii") as out2:
    for i in range(k):
        qn1, s1, q1 = r1[i]
        qn2, s2, q2 = r2[i]
        if qn1 != qn2:
            raise RuntimeError(f"SRR15202213 QNAME mismatch at {i}: {qn1} != {qn2}")
        if len(s1) >= 35 and len(s2) >= 35:
            out1.write(f"@{qn1}\n{s1}\n+\n{q1}\n")
            out2.write(f"@{qn2}\n{s2}\n+\n{q2}\n")
print(f"    SampleB_FFPE_ILM_24h: {k} PE pairs extracted")
PY
    bwa mem -v 1 -t 4 -R "@RG\\tID:SampleB_FFPE_24h\\tSM:SampleB_FFPE_24h\\tPL:ILLUMINA" \
        "$GRCH38_REF" "$FASTQ_DIR/SampleB_FFPE_R1.fastq" "$FASTQ_DIR/SampleB_FFPE_R2.fastq" \
        | samtools sort -@ 4 -o "${FFPE_ILM_BAM}.tmp"
    rm -f "$FASTQ_DIR/SampleB_FFPE_R1.fastq" "$FASTQ_DIR/SampleB_FFPE_R2.fastq"
    mv -f "${FFPE_ILM_BAM}.tmp" "$FFPE_ILM_BAM"
    samtools index -@ 4 "$FFPE_ILM_BAM"
    samtools quickcheck "$FFPE_ILM_BAM"
fi

# Intersect SEQC2 HC.bed (fetched via stage_verified_sha256 on cold hosts) with slices.bed -> ffpe/eval.bed
SEQC2_HC_BED="$G4_DIR/seqc2/truth/HC.bed"
if [ ! -s "$SEQC2_HC_BED" ]; then
    SEQC2_HC_BED="$RAW_DIR/High-Confidence_Regions_v1.2.bed"
    stage_verified_sha256 \
        "https://ftp-trace.ncbi.nlm.nih.gov/seqc/ftp/Somatic_Mutation_WG/release/v1.2.1/High-Confidence_Regions_v1.2.bed" \
        "dedaa36a956d6121fb8fccd9ae1891a4fefd608ff31ab277cb55d7c96bb4a6c4" \
        "$SEQC2_HC_BED"
fi
python3 - "$FFPE_DIR/slices.bed" "$SEQC2_HC_BED" "$FFPE_DIR/eval.bed" "$FFPE_DIR/FFX_IL_T_24h_1.slice.bam" "$GRCH38_REF" \
    "$FFPE_DIR/FFX_IL_T_2h_1.slice.bam" "$FFPE_DIR/FFX_IL_N_2h_2.slice.bam" \
    "$FFPE_DIR/FFX_IL_T_6h_1.slice.bam" "$FFPE_DIR/FFX_IL_N_6h_2.slice.bam" \
    "$FFPE_DIR/FFX_IL_N_24h_2.slice.bam" <<'PY'
import math, os, re, subprocess, sys
from collections import defaultdict

slices_bed, hc_bed, eval_bed, ffx_t_bam, ref_fa = sys.argv[1:6]
extra_ffx_bams = sys.argv[6:]

def read_bed(path):
    by_chr = defaultdict(list)
    with open(path, "r", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            p = ln.rstrip("\n").split("\t")
            by_chr[p[0]].append((int(p[1]), int(p[2])))
    for c in by_chr:
        by_chr[c].sort()
    return by_chr

a = read_bed(slices_bed)
if os.path.isfile(hc_bed):
    b = read_bed(hc_bed)
    with open(eval_bed, "w", encoding="utf-8") as out:
        for c in sorted(set(a) & set(b)):
            j = 0
            b_ivs = b[c]
            for s1, e1 in a[c]:
                while j < len(b_ivs) and b_ivs[j][1] <= s1:
                    j += 1
                k = j
                while k < len(b_ivs) and b_ivs[k][0] < e1:
                    s, e = max(s1, b_ivs[k][0]), min(e1, b_ivs[k][1])
                    if s < e:
                        out.write(f"{c}\t{s}\t{e}\n")
                    k += 1
else:
    with open(slices_bed, "r", encoding="utf-8") as src, open(eval_bed, "w", encoding="utf-8") as dst:
        dst.write(src.read())

# Verify @SQ contig lengths and non-empty primary reads across all 2h/6h/24h FFX slices
for bam_p in [ffx_t_bam, *extra_ffx_bams]:
    hdr = subprocess.check_output(["samtools", "view", "-H", bam_p], text=True)
    sq_lens = {}
    for ln in hdr.splitlines():
        if ln.startswith("@SQ\t"):
            fields = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
            sq_lens[fields.get("SN", "")] = fields.get("LN", "")
    if sq_lens.get("chr17") != "83257441" or sq_lens.get("chr1") != "248956422":
        raise RuntimeError(
            f"{os.path.basename(bam_p)} @SQ mismatch against GRCh38.d1.vd1.fa: "
            f"{sq_lens.get('chr1')}, {sq_lens.get('chr17')}"
        )
    n_primary = int(
        subprocess.check_output(["samtools", "view", "-c", "-F", "2308", bam_p], text=True).strip()
    )
    if n_primary < 10000:
        raise RuntimeError(
            f"{os.path.basename(bam_p)}: expected >= 10000 primary mapped reads, got {n_primary}"
        )
    print(f"    SEQC2 FFPE @SQ verified: {os.path.basename(bam_p)} primary_mapped={n_primary}")

# Scan all 7 slices.bed regions for genuine C>T / G>A FFPE orientation-biased loci (AF < 0.10, SOB >= 0.80, OBP < 0.01)
cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")

def fisher_two_sided(a, b, c, d):
    n = a + b + c + d
    if n == 0:
        return 1.0
    r1, r2, c1, c2 = a + b, c + d, a + c, b + d
    def log_hyper(x):
        return (
            math.lgamma(r1 + 1) + math.lgamma(r2 + 1) + math.lgamma(c1 + 1) + math.lgamma(c2 + 1)
            - math.lgamma(n + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1)
            - math.lgamma(c1 - x + 1) - math.lgamma(r2 - c1 + x + 1)
        )
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    lp_obs = log_hyper(a)
    p = 0.0
    for x in range(lo, hi + 1):
        lp = log_hyper(x)
        if lp <= lp_obs + 1e-12:
            p += math.exp(lp)
    return min(1.0, p)

ffpe_artifacts = 0
for chrom in sorted(a.keys()):
    for s0, e0 in a[chrom]:
        win_start1 = s0 + 1
        ref_seq = "".join(
            ln.strip().upper()
            for ln in subprocess.check_output(
                ["samtools", "faidx", ref_fa, f"{chrom}:{win_start1}-{e0}"], text=True
            ).splitlines()
            if not ln.startswith(">")
        )
        counts = defaultdict(lambda: defaultdict(lambda: [0, 0]))
        proc = subprocess.Popen(
            ["samtools", "view", "-F", "2820", ffx_t_bam, f"{chrom}:{win_start1}-{e0}"],
            stdout=subprocess.PIPE,
            text=True,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            f = line.rstrip("\n").split("\t")
            flag = int(f[1])
            if (flag & 0x1) == 0 or (flag & 0xC0) not in (0x40, 0x80) or int(f[4]) < 20:
                continue
            is_rev = (flag & 0x10) != 0
            is_r1 = (flag & 0x40) != 0
            ori_idx = 0 if (is_r1 != is_rev) else 1
            rpos1 = int(f[3])
            qpos = 0
            seq = f[9].upper()
            qual = f[10]
            for n_s, op in cigar_re.findall(f[5]):
                n = int(n_s)
                if op in "M=X":
                    for k in range(n):
                        p1 = rpos1 + k
                        if win_start1 <= p1 < win_start1 + len(ref_seq):
                            if ord(qual[qpos + k]) - 33 >= 20:
                                b = seq[qpos + k]
                                if b in "ACGT":
                                    counts[p1][b][ori_idx] += 1
                    rpos1 += n
                    qpos += n
                elif op in "IS":
                    qpos += n
                elif op in "DN":
                    rpos1 += n
        if proc.wait() != 0:
            raise RuntimeError("samtools view failed during FFPE artifact verification")

        for p1, bmap in counts.items():
            ref_b = ref_seq[p1 - win_start1]
            if ref_b not in ("C", "G"):
                continue
            alt_b = "T" if ref_b == "C" else "A"
            rf1, rf2 = bmap[ref_b]
            af1, af2 = bmap[alt_b]
            vd = af1 + af2
            dp = sum(v[0] + v[1] for v in bmap.values())
            if vd >= 4 and dp >= 30:
                af = vd / dp
                sob = abs(af1 - af2) / vd
                obp = fisher_two_sided(rf1, rf2, af1, af2)
                if af < 0.10 and sob >= 0.80 and obp < 0.01:
                    ffpe_artifacts += 1

if ffpe_artifacts < 4:
    raise RuntimeError(f"Expected >= 4 real C>T/G>A FFPE orientation-bias loci across slices.bed, got {ffpe_artifacts}")
print(f"    SEQC2 24h FFPE verified: {ffpe_artifacts} C>T/G>A orientation-biased loci (AF<0.10, SOB>=0.80, OBP<0.01) across slices.bed")
PY

# -----------------------------------------------------------------------------
# Modality 15: Multi-Individual NIST GIAB PacBio HiFi Revio (v120/hifi/, N=4)
# -----------------------------------------------------------------------------
echo "[3/6] Staging Modality 15 — Multi-Individual NIST GIAB PacBio HiFi Revio (HG002 + CMRG, HG003, HG008-T|N)..."

HIFI_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031"
HIFI_BAM_NAME="HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam"
HIFI_BAI_SHA="cbf3d4260a6d7acd7b9bcbfb2fa056a1fe7b367254ebdf17cf2f8cf5f422b63b"
LR_REGION="chr20:10000000-11500000"
LR_HG003_REGION="chr20:10000000-10500000"
CMRG_REGION="chr20:45898000-45913000"

stream_verified_bam_slice --threads 4 \
    "HG002_PacBio_HiFi_Revio_chr20_10_11p5M" \
    "$HIFI_BASE/$HIFI_BAM_NAME" \
    "$HIFI_BASE/${HIFI_BAM_NAME}.bai" \
    "$HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HIFI_BAM_NAME}.bai" \
    "$LR_REGION" \
    "$HIFI_DIR/HG002.hifi.chr20_10_11p5M.bam"

printf 'chr20\t10000000\t11500000\tHG002_CHR20_10_11P5M\n' > "$HIFI_DIR/hg002_longread_chr20.bed"

HG002_BENCH_BED="$G4_DIR/hg002/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
HG002_BENCH_BED_SHA="fba9a57c36ec88e5d14ea3e259c8866c7935f4998d3ec0fa2d6c3962da5b5575"
if [ ! -f "$HG002_BENCH_BED" ] || [ "$(portable_sha256 "$HG002_BENCH_BED")" != "$HG002_BENCH_BED_SHA" ]; then
    stage_verified_sha256 \
        "https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" \
        "$HG002_BENCH_BED_SHA" \
        "$RAW_DIR/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
    HG002_BENCH_BED="$RAW_DIR/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
fi

awk '$1 == "chr20" && $3 > 10000000 && $2 < 11500000 {
    s = ($2 < 10000000 ? 10000000 : $2);
    e = ($3 > 11500000 ? 11500000 : $3);
    if (s < e) printf "%s\t%d\t%d\n", $1, s, e;
}' "$HG002_BENCH_BED" > "$HIFI_DIR/eval.bed"

# HG002 CMRG v1.00 challenging medically relevant genes window (chr20:45,898,000-45,913,000)
stream_verified_bam_slice --threads 4 \
    "HG002_PacBio_HiFi_Revio_CMRG_chr20" \
    "$HIFI_BASE/$HIFI_BAM_NAME" \
    "$HIFI_BASE/${HIFI_BAM_NAME}.bai" \
    "$HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HIFI_BAM_NAME}.bai" \
    "$CMRG_REGION" \
    "$HIFI_DIR/HG002.hifi.cmrg_chr20_45p898_45p913M.bam"

printf 'chr20\t45898000\t45913000\tHG002_CMRG_CHR20_45P898_45P913M\n' > "$HIFI_DIR/hg002_cmrg_chr20.bed"

CMRG_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant"
CMRG_BED_SHA="dc77803bb474802fd3213d2f3649076dc14675d3b3c0ae3284036be09d2813f7"
CMRG_VCF_SHA="80f18efa283d953cfc615d30dd01b1ff80debcc46f52042b942da783acd48da2"
CMRG_TBI_SHA="d3ddfd35884bf9d8dcde4fdba0ae10edbb539b87207df5d4e5db2f7aec925231"

CMRG_BED="$G4_DIR/wave4/hg002_cmrg_mosaic/HG002_GRCh38_CMRG_smallvar_v1.00.bed"
if [ ! -f "$CMRG_BED" ] || [ "$(portable_sha256 "$CMRG_BED")" != "$CMRG_BED_SHA" ]; then
    stage_verified_sha256 "$CMRG_BASE/HG002_GRCh38_CMRG_smallvar_v1.00.bed" "$CMRG_BED_SHA" \
        "$RAW_DIR/HG002_GRCh38_CMRG_smallvar_v1.00.bed"
    CMRG_BED="$RAW_DIR/HG002_GRCh38_CMRG_smallvar_v1.00.bed"
fi
CMRG_VCF="$G4_DIR/wave4/hg002_cmrg_mosaic/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
if [ ! -f "$CMRG_VCF" ] || [ "$(portable_sha256 "$CMRG_VCF")" != "$CMRG_VCF_SHA" ] \
   || [ ! -f "${CMRG_VCF}.tbi" ] || [ "$(portable_sha256 "${CMRG_VCF}.tbi")" != "$CMRG_TBI_SHA" ]; then
    stage_verified_sha256 "$CMRG_BASE/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz" "$CMRG_VCF_SHA" \
        "$RAW_DIR/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
    stage_verified_sha256 "$CMRG_BASE/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz.tbi" "$CMRG_TBI_SHA" \
        "$RAW_DIR/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz.tbi"
    CMRG_VCF="$RAW_DIR/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
fi

awk '$1 == "chr20" && $3 > 45898000 && $2 < 45913000 {
    s = ($2 < 45898000 ? 45898000 : $2);
    e = ($3 > 45913000 ? 45913000 : $3);
    if (s < e) printf "%s\t%d\t%d\n", $1, s, e;
}' "$CMRG_BED" > "$HIFI_DIR/hg002_cmrg_eval.bed"

if [ "${FORCE_RESTAGE:-0}" = "1" ] || [ ! -s "$HIFI_DIR/hg002_cmrg_truth.vcf.gz" ] || [ ! -s "$HIFI_DIR/hg002_cmrg_truth.vcf.gz.tbi" ]; then
    bcftools view -Oz -o "$HIFI_DIR/hg002_cmrg_truth.vcf.gz.tmp" "$CMRG_VCF" "$CMRG_REGION"
    mv -f "$HIFI_DIR/hg002_cmrg_truth.vcf.gz.tmp" "$HIFI_DIR/hg002_cmrg_truth.vcf.gz"
    bcftools index -f -t "$HIFI_DIR/hg002_cmrg_truth.vcf.gz"
fi

# HG003 PacBio HiFi Revio 46x (chr20:10,000,000-10,500,000 + GIAB v4.2.1 truth VCF/BED)
HG003_HIFI_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG003_NA24149_father/PacBio_HiFi-Revio_20231031"
HG003_HIFI_BAM_NAME="HG003_PacBio-HiFi-Revio_20231031_46x_GRCh38-GIABv3.bam"
HG003_HIFI_BAI_SHA="d342aaeedc681e926309ef7ecadc88ab6e8b33e0f71f79ba93b1608d66384349"

stream_verified_bam_slice --threads 4 \
    "HG003_PacBio_HiFi_Revio_chr20_10_10p5M" \
    "$HG003_HIFI_BASE/$HG003_HIFI_BAM_NAME" \
    "$HG003_HIFI_BASE/${HG003_HIFI_BAM_NAME}.bai" \
    "$HG003_HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG003_HIFI_BAM_NAME}.bai" \
    "$LR_HG003_REGION" \
    "$HIFI_DIR/HG003.hifi.chr20_10_10p5M.bam"

printf 'chr20\t10000000\t10500000\tHG003_CHR20_10_10P5M\n' > "$HIFI_DIR/hg003_hifi_chr20.bed"

HG003_TRUTH_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG003_NA24149_father/NISTv4.2.1/GRCh38"
HG003_BENCH_BED_SHA="652afd3046705af3200f9c87c255fef11bb212dd76c75a19999c9b2df8a3180c"
HG003_TRUTH_TBI_SHA="989305947e5af2e81ca8ad1087262a12cc87499b36163c49a7878dc9e18fcaa5"
HG003_BENCH_BED="$RAW_DIR/HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
HG003_TRUTH_TBI="$RAW_DIR/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi"

stage_verified_sha256 \
    "$HG003_TRUTH_BASE/HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" \
    "$HG003_BENCH_BED_SHA" "$HG003_BENCH_BED"
stage_verified_sha256 \
    "$HG003_TRUTH_BASE/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi" \
    "$HG003_TRUTH_TBI_SHA" "$HG003_TRUTH_TBI"

awk '$1 == "chr20" && $3 > 10000000 && $2 < 10500000 {
    s = ($2 < 10000000 ? 10000000 : $2);
    e = ($3 > 10500000 ? 10500000 : $3);
    if (s < e) printf "%s\t%d\t%d\n", $1, s, e;
}' "$HG003_BENCH_BED" > "$HIFI_DIR/hg003_eval.bed"

if [ "${FORCE_RESTAGE:-0}" = "1" ] || [ ! -s "$HIFI_DIR/hg003_truth.vcf.gz" ] || [ ! -s "$HIFI_DIR/hg003_truth.vcf.gz.tbi" ]; then
    _vcf_ok=0
    for _att in 1 2 3; do
        rm -f "$HIFI_DIR/hg003_truth.vcf.gz.tmp"
        if bcftools view -Oz -o "$HIFI_DIR/hg003_truth.vcf.gz.tmp" \
            "${HG003_TRUTH_BASE}/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz##idx##${HG003_TRUTH_TBI}" \
            "$LR_HG003_REGION"; then
            mv -f "$HIFI_DIR/hg003_truth.vcf.gz.tmp" "$HIFI_DIR/hg003_truth.vcf.gz"
            bcftools index -f -t "$HIFI_DIR/hg003_truth.vcf.gz"
            _vcf_ok=1
            break
        fi
        sleep $(( _att * 2 ))
    done
    if [ "$_vcf_ok" -ne 1 ]; then
        echo "ERROR: failed to stream HG003 v4.2.1 truth VCF slice ($LR_HG003_REGION)" >&2
        exit 1
    fi
    unset _vcf_ok _att
fi

# Shared 4-window NIST GIAB HG008 V0.6 positive somatic SV BED (used by both HiFi & ONT paired slices)
cat > "$ONT_DIR/hg008_v06_sv_chr20.bed" <<'EOF'
chr20	21975000	22030000	HG008_V06_SV_DEL44K
chr20	38425000	38435000	HG008_V06_SV_INVDUP
chr20	40905000	40910000	HG008_V06_SV_DEL94
chr20	51790000	51805000	HG008_V06_SV_DEL1368
EOF

# Paired HG008-T (116x) | HG008-N-P (35x) PacBio HiFi Revio (1.5 Mbp v0.4/0-SV + 4 V0.6 somatic SV windows)
HG008_HIFI_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/PacBio_Revio_20240125"
HG008_T_HIFI_NAME="HG008-T_PacBio-HiFi-Revio_20240125_116x_GRCh38-GIABv3.bam"
HG008_T_HIFI_BAI_SHA="5a9ba30e8bb05379bfd99d97a2212fc7648cd428fb7b8a6fd45c56242266f23a"
HG008_N_HIFI_NAME="HG008-N-P_PacBio-HiFi-Revio_20240125_35x_GRCh38-GIABv3.bam"
HG008_N_HIFI_BAI_SHA="60c82e1a6df9cf3ed359f43fa5dc19f29ba01dd5aa3798c0e48572d4f75673aa"

stream_verified_bam_slice --threads 4 \
    "HG008-T_PacBio_HiFi_Revio_chr20_10_11p5M" \
    "$HG008_HIFI_BASE/$HG008_T_HIFI_NAME" \
    "$HG008_HIFI_BASE/${HG008_T_HIFI_NAME}.bai" \
    "$HG008_T_HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_T_HIFI_NAME}.bai" \
    "$LR_REGION" \
    "$HIFI_DIR/HG008-T.hifi.chr20_10_11p5M.bam"

stream_verified_bam_slice --threads 4 \
    "HG008-N_PacBio_HiFi_Revio_chr20_10_11p5M" \
    "$HG008_HIFI_BASE/$HG008_N_HIFI_NAME" \
    "$HG008_HIFI_BASE/${HG008_N_HIFI_NAME}.bai" \
    "$HG008_N_HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_N_HIFI_NAME}.bai" \
    "$LR_REGION" \
    "$HIFI_DIR/HG008-N.hifi.chr20_10_11p5M.bam"

stream_verified_bam_slice --bed "$ONT_DIR/hg008_v06_sv_chr20.bed" --threads 4 \
    "HG008-T_PacBio_HiFi_Revio_v06_sv_chr20" \
    "$HG008_HIFI_BASE/$HG008_T_HIFI_NAME" \
    "$HG008_HIFI_BASE/${HG008_T_HIFI_NAME}.bai" \
    "$HG008_T_HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_T_HIFI_NAME}.bai" \
    "" \
    "$HIFI_DIR/HG008-T.hifi.v06_sv_chr20.bam"

stream_verified_bam_slice --bed "$ONT_DIR/hg008_v06_sv_chr20.bed" --threads 4 \
    "HG008-N_PacBio_HiFi_Revio_v06_sv_chr20" \
    "$HG008_HIFI_BASE/$HG008_N_HIFI_NAME" \
    "$HG008_HIFI_BASE/${HG008_N_HIFI_NAME}.bai" \
    "$HG008_N_HIFI_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_N_HIFI_NAME}.bai" \
    "" \
    "$HIFI_DIR/HG008-N.hifi.v06_sv_chr20.bam"

printf 'chr20\t10000000\t11500000\tHG008_HIFI_CHR20_10_11P5M\n' > "$HIFI_DIR/hg008_hifi_chr20.bed"

python3 - \
    "$HIFI_DIR/HG002.hifi.chr20_10_11p5M.bam" \
    "$HIFI_DIR/eval.bed" \
    "$HIFI_DIR/HG002.hifi.cmrg_chr20_45p898_45p913M.bam" \
    "$HIFI_DIR/hg002_cmrg_truth.vcf.gz" \
    "$HIFI_DIR/HG003.hifi.chr20_10_10p5M.bam" \
    "$HIFI_DIR/hg003_eval.bed" \
    "$HIFI_DIR/hg003_truth.vcf.gz" \
    "$HIFI_DIR/HG008-T.hifi.chr20_10_11p5M.bam" \
    "$HIFI_DIR/HG008-N.hifi.chr20_10_11p5M.bam" \
    "$HIFI_DIR/HG008-T.hifi.v06_sv_chr20.bam" \
    "$HIFI_DIR/HG008-N.hifi.v06_sv_chr20.bam" \
    "$ONT_DIR/hg008_v06_sv_chr20.bed" <<'PY'
import gzip, statistics, subprocess, sys

(
    hg002_bam, eval_bed, cmrg_bam, cmrg_vcf,
    hg003_bam, hg003_eval, hg003_vcf,
    hg008_t_bam, hg008_n_bam, hg008_t_sv, hg008_n_sv,
    v06_win_bed,
) = sys.argv[1:13]

def check_hifi_bam(bam_p, min_reads, min_med):
    hdr = subprocess.check_output(["samtools", "view", "-H", bam_p], text=True)
    if not any(ln.startswith("@SQ\t") and "SN:chr20" in ln and "LN:64444167" in ln for ln in hdr.splitlines()):
        raise RuntimeError(f"@SQ chr20 LN:64444167 check failed on {bam_p}")
    lens = []
    proc = subprocess.Popen(["samtools", "view", "-F", "2308", bam_p], stdout=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    for idx, ln in enumerate(proc.stdout):
        f = ln.split("\t")
        if f[9] != "*":
            lens.append(len(f[9]))
        if idx >= 1999:
            break
    proc.stdout.close()
    proc.wait()
    med_len = int(statistics.median(lens)) if lens else 0
    if len(lens) < min_reads or med_len < min_med:
        raise RuntimeError(f"HiFi validation failed on {bam_p}: sampled={len(lens)}, median_len={med_len}")
    return len(lens), med_len

_, med_002 = check_hifi_bam(hg002_bam, 500, 12000)
n_cmrg_r, med_cmrg = check_hifi_bam(cmrg_bam, 20, 10000)
n_003_r, med_003 = check_hifi_bam(hg003_bam, 500, 12000)
n_008t_r, med_008t = check_hifi_bam(hg008_t_bam, 1000, 10000)
n_008n_r, med_008n = check_hifi_bam(hg008_n_bam, 500, 10000)
n_008tsv_r, _ = check_hifi_bam(hg008_t_sv, 200, 10000)
n_008nsv_r, _ = check_hifi_bam(hg008_n_sv, 50, 10000)

hifi_sv_win_counts = []
for ln in open(v06_win_bed, "r", encoding="utf-8"):
    if not ln.strip():
        continue
    c, s, e, nm = ln.rstrip("\n").split("\t")[:4]
    reg = f"{c}:{int(s) + 1}-{e}"
    nt = int(subprocess.check_output(["samtools", "view", "-c", "-F", "260", hg008_t_sv, reg], text=True).strip())
    nn = int(subprocess.check_output(["samtools", "view", "-c", "-F", "260", hg008_n_sv, reg], text=True).strip())
    if nt < 20 or nn < 20:
        raise RuntimeError(f"HiFi V0.6 SV window {nm} ({reg}) insufficient reads: T={nt}, N={nn}")
    hifi_sv_win_counts.append(f"{nm}:{nt}/{nn}")

n_eval = sum(1 for ln in open(eval_bed, "r", encoding="utf-8") if ln.strip())
n_003_eval = sum(1 for ln in open(hg003_eval, "r", encoding="utf-8") if ln.strip())
n_cmrg_vars = sum(1 for ln in gzip.open(cmrg_vcf, "rt", encoding="utf-8") if ln and not ln.startswith("#"))
n_003_vars = sum(1 for ln in gzip.open(hg003_vcf, "rt", encoding="utf-8") if ln and not ln.startswith("#"))
if n_eval < 100 or n_cmrg_vars < 15 or n_003_eval < 50 or n_003_vars < 1000:
    raise RuntimeError(
        f"Modality 15 truth validation failed: hg002_eval={n_eval}, cmrg_vars={n_cmrg_vars}, "
        f"hg003_eval={n_003_eval}, hg003_vars={n_003_vars}"
    )
print(
    f"    Modality 15 HiFi verified: HG002 med={med_002}bp (eval={n_eval}), "
    f"HG002-CMRG={n_cmrg_r}r/{med_cmrg}bp ({n_cmrg_vars} truth vars), "
    f"HG003 med={med_003}bp ({n_003_vars} truth vars), "
    f"HG008-T|N med={med_008t}/{med_008n}bp (V0.6 SV={n_008tsv_r}/{n_008nsv_r} sampled)"
)
PY

# -----------------------------------------------------------------------------
# Modality 16: Multi-Individual NIST GIAB ONT R10.4.1 Dorado & ONT-UL (v120/ont/, N=3)
# -----------------------------------------------------------------------------
echo "[4/6] Staging Modality 16 — Multi-Individual NIST GIAB ONT (HG008-T|N 1.5M + V0.6 Somatic SV Windows, HG002 & HG003 ONT-UL)..."

HG008_T_ONT_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/UCSC_ONT_20231003"
HG008_T_ONT_NAME="HG008-T_GRCh38_GIABv3_ONT-R10.4.1-doradov0.3.4-5mCG-5hmC_63x_UCSC_20230905.bam"
HG008_T_ONT_BAI_SHA="69d31cc6e8fb0fbcd9fb458f20a78d7c66d26da22fe0c72ce5ab3569409906bb"

HG008_N_ONT_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/Northeastern_ONT-std_20240422"
HG008_N_ONT_NAME="HG008-N-P_GRCh38-GIABv3_ONT-R1041-dorado_0.5.3_5mC_5hmC_41x.bam"
HG008_N_ONT_BAI_SHA="9d85e3f67569cc0799517d9b890e2fcf31c78dff3f1d4f4c5c27a3ee4aab2bfc"

HG002_UL_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/UCSC_Ultralong_OxfordNanopore_Promethion"
HG002_UL_NAME="HG002_GRCh38_ONT-UL_UCSC_20200508.phased.bam"
HG002_UL_BAI_SHA="bcc723a6f8467005a75591a22fd148e036311b4d48990ecfe38cd5e37d214368"

HG003_UL_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG003_NA24149_father/UCSC_Ultralong_OxfordNanopore_Promethion"
HG003_UL_NAME="HG003_GRCh38_ONT-UL_UCSC_20200508.bam"
HG003_UL_BAI_SHA="00c483d222d995ec9ba251a68e025a3002f734094b942e44ffceb0ec937f8b67"

stream_verified_bam_slice --threads 4 \
    "HG008-T_ONT_R1041_chr20_10_11p5M" \
    "$HG008_T_ONT_BASE/$HG008_T_ONT_NAME" \
    "$HG008_T_ONT_BASE/${HG008_T_ONT_NAME}.bai" \
    "$HG008_T_ONT_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_T_ONT_NAME}.bai" \
    "$LR_REGION" \
    "$ONT_DIR/HG008-T.ont.chr20_10_11p5M.bam"

stream_verified_bam_slice --threads 4 \
    "HG008-N_ONT_R1041_chr20_10_11p5M" \
    "$HG008_N_ONT_BASE/$HG008_N_ONT_NAME" \
    "$HG008_N_ONT_BASE/${HG008_N_ONT_NAME}.bai" \
    "$HG008_N_ONT_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_N_ONT_NAME}.bai" \
    "$LR_REGION" \
    "$ONT_DIR/HG008-N.ont.chr20_10_11p5M.bam"

stream_verified_bam_slice --threads 4 \
    "HG002_ONT_UL_chr20_10_11p5M" \
    "$HG002_UL_BASE/$HG002_UL_NAME" \
    "$HG002_UL_BASE/${HG002_UL_NAME}.bai" \
    "$HG002_UL_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG002_UL_NAME}.bai" \
    "$LR_REGION" \
    "$ONT_DIR/HG002.ont_ul.chr20_10_11p5M.bam"

stream_verified_bam_slice --threads 4 \
    "HG003_ONT_UL_chr20_10_10p5M" \
    "$HG003_UL_BASE/$HG003_UL_NAME" \
    "$HG003_UL_BASE/${HG003_UL_NAME}.bai" \
    "$HG003_UL_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG003_UL_NAME}.bai" \
    "$LR_HG003_REGION" \
    "$ONT_DIR/HG003.ont_ul.chr20_10_10p5M.bam"

stream_verified_bam_slice --bed "$ONT_DIR/hg008_v06_sv_chr20.bed" --threads 4 \
    "HG008-T_ONT_R1041_v06_sv_chr20" \
    "$HG008_T_ONT_BASE/$HG008_T_ONT_NAME" \
    "$HG008_T_ONT_BASE/${HG008_T_ONT_NAME}.bai" \
    "$HG008_T_ONT_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_T_ONT_NAME}.bai" \
    "" \
    "$ONT_DIR/HG008-T.ont.v06_sv_chr20.bam"

stream_verified_bam_slice --bed "$ONT_DIR/hg008_v06_sv_chr20.bed" --threads 4 \
    "HG008-N_ONT_R1041_v06_sv_chr20" \
    "$HG008_N_ONT_BASE/$HG008_N_ONT_NAME" \
    "$HG008_N_ONT_BASE/${HG008_N_ONT_NAME}.bai" \
    "$HG008_N_ONT_BAI_SHA" \
    "$BAI_CACHE_DIR/${HG008_N_ONT_NAME}.bai" \
    "" \
    "$ONT_DIR/HG008-N.ont.v06_sv_chr20.bam"

printf 'chr20\t10000000\t11500000\tHG008_CHR20_10_11P5M\n' > "$ONT_DIR/hg008_ont_chr20.bed"
printf 'chr20\t10000000\t11500000\tHG002_ONT_UL_CHR20_10_11P5M\n' > "$ONT_DIR/hg002_ont_ul_chr20.bed"
printf 'chr20\t10000000\t10500000\tHG003_ONT_UL_CHR20_10_10P5M\n' > "$ONT_DIR/hg003_ont_ul_chr20.bed"
cp -f "$HIFI_DIR/eval.bed" "$ONT_DIR/hg002_eval.bed"
cp -f "$HIFI_DIR/hg003_eval.bed" "$ONT_DIR/hg003_eval.bed"

HG008_V04_BED="$G4_DIR/hg008/truth/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed"
HG008_V04_BED_SHA="fb4a5600bb8abc61e2394aa4f5b5abe7e5c5c199a0a2dc2a94bf9a5e8fd616c4"
if [ ! -f "$HG008_V04_BED" ] || [ "$(portable_sha256 "$HG008_V04_BED")" != "$HG008_V04_BED_SHA" ]; then
    stage_verified_sha256 \
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.4-20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed" \
        "$HG008_V04_BED_SHA" \
        "$RAW_DIR/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed"
    HG008_V04_BED="$RAW_DIR/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed"
fi

awk '$1 == "chr20" && $3 > 10000000 && $2 < 11500000 {
    s = ($2 < 10000000 ? 10000000 : $2);
    e = ($3 > 11500000 ? 11500000 : $3);
    if (s < e) printf "%s\t%d\t%d\n", $1, s, e;
}' "$HG008_V04_BED" > "$ONT_DIR/hg008_v04_eval.bed"
cp -f "$ONT_DIR/hg008_v04_eval.bed" "$HIFI_DIR/hg008_v04_eval.bed"

# NIST GIAB HG008-T V0.6 Somatic SV/BND Draft Benchmark truth VCF & BED for the 4 positive chr20 windows
HG008_V06_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-stvar-CNV_DraftBenchmark_V0.6-20261006/GRCh38"
HG008_V06_SV_VCF_SHA="a04b03e291ea42a97a6d9c7b809af27fd7358b1c9b65ed6ac5026c2ab60ff194"
HG008_V06_SV_TBI_SHA="6d54519cf7a3b9fb576b4424d6c3b6dcf9abc1985cd1e74d3104ef0bc9025a4b"
HG008_V06_SV_BED_SHA="bf4ae15c4860cb1aab553ad72b9694f8b0c8762fafcd27d03af07c4472c90f77"

HG008_V06_VCF="$G4_DIR/hg008/truth/GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz"
if [ ! -f "$HG008_V06_VCF" ] || [ "$(portable_sha256 "$HG008_V06_VCF")" != "$HG008_V06_SV_VCF_SHA" ] \
   || [ ! -f "${HG008_V06_VCF}.tbi" ] || [ "$(portable_sha256 "${HG008_V06_VCF}.tbi")" != "$HG008_V06_SV_TBI_SHA" ]; then
    stage_verified_sha256 "$HG008_V06_BASE/GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz" \
        "$HG008_V06_SV_VCF_SHA" "$RAW_DIR/GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz"
    stage_verified_sha256 "$HG008_V06_BASE/GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz.tbi" \
        "$HG008_V06_SV_TBI_SHA" "$RAW_DIR/GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz.tbi"
    HG008_V06_VCF="$RAW_DIR/GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz"
fi
HG008_V06_BED="$G4_DIR/hg008/truth/GRCh38_HG008-T-V0.6_somatic-stvar-clonal_and_subclonal.draftbenchmark.bed"
if [ ! -f "$HG008_V06_BED" ] || [ "$(portable_sha256 "$HG008_V06_BED")" != "$HG008_V06_SV_BED_SHA" ]; then
    stage_verified_sha256 "$HG008_V06_BASE/GRCh38_HG008-T-V0.6_somatic-stvar-clonal_and_subclonal.draftbenchmark.bed" \
        "$HG008_V06_SV_BED_SHA" "$RAW_DIR/GRCh38_HG008-T-V0.6_somatic-stvar-clonal_and_subclonal.draftbenchmark.bed"
    HG008_V06_BED="$RAW_DIR/GRCh38_HG008-T-V0.6_somatic-stvar-clonal_and_subclonal.draftbenchmark.bed"
fi

python3 - "$ONT_DIR/hg008_v06_sv_chr20.bed" "$HG008_V06_BED" "$ONT_DIR/hg008_v06_sv_eval.bed" <<'PY'
import sys

win_bed, bench_bed, out_bed = sys.argv[1:4]
wins = [
    (p[0], int(p[1]), int(p[2]))
    for ln in open(win_bed, "r", encoding="utf-8")
    if ln.strip() and not ln.startswith("#")
    for p in [ln.rstrip("\n").split("\t")]
]
bench = [
    (p[0], int(p[1]), int(p[2]))
    for ln in open(bench_bed, "r", encoding="utf-8")
    if ln.strip() and not ln.startswith("#")
    for p in [ln.rstrip("\n").split("\t")]
    if p[0] == "chr20"
]
with open(out_bed, "w", encoding="utf-8") as out:
    for wc, ws, we in wins:
        for bc, bs, be in bench:
            if bc == wc:
                s, e = max(ws, bs), min(we, be)
                if s < e:
                    out.write(f"{wc}\t{s}\t{e}\n")
PY

if [ "${FORCE_RESTAGE:-0}" = "1" ] || [ ! -s "$ONT_DIR/hg008_v06_sv_truth.vcf.gz" ] || [ ! -s "$ONT_DIR/hg008_v06_sv_truth.vcf.gz.tbi" ]; then
    bcftools view -Oz -R "$ONT_DIR/hg008_v06_sv_chr20.bed" \
        -o "$ONT_DIR/hg008_v06_sv_truth.vcf.gz.tmp" "$HG008_V06_VCF"
    mv -f "$ONT_DIR/hg008_v06_sv_truth.vcf.gz.tmp" "$ONT_DIR/hg008_v06_sv_truth.vcf.gz"
    bcftools index -f -t "$ONT_DIR/hg008_v06_sv_truth.vcf.gz"
fi

python3 - \
    "$ONT_DIR/HG008-T.ont.chr20_10_11p5M.bam" \
    "$ONT_DIR/HG002.ont_ul.chr20_10_11p5M.bam" \
    "$ONT_DIR/HG003.ont_ul.chr20_10_10p5M.bam" \
    "$ONT_DIR/HG008-T.ont.v06_sv_chr20.bam" \
    "$ONT_DIR/HG008-N.ont.v06_sv_chr20.bam" \
    "$ONT_DIR/hg008_v04_eval.bed" \
    "$ONT_DIR/hg008_v06_sv_chr20.bed" \
    "$ONT_DIR/hg008_v06_sv_truth.vcf.gz" <<'PY'
import gzip, re, subprocess, sys

(
    hg008_bam, ul_bam, hg003_ul_bam, hg008_t_sv_bam, hg008_n_sv_bam,
    v04_bed, v06_win_bed, v06_truth_vcf,
) = sys.argv[1:9]
cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")

for b in (hg008_bam, ul_bam, hg003_ul_bam, hg008_t_sv_bam, hg008_n_sv_bam):
    hdr = subprocess.check_output(["samtools", "view", "-H", b], text=True)
    if not any(ln.startswith("@SQ\t") and "SN:chr20" in ln and "LN:64444167" in ln for ln in hdr.splitlines()):
        raise RuntimeError(f"@SQ chr20 LN:64444167 check failed on {b}")

v04_bp = sum(
    int(ln.split("\t")[2]) - int(ln.split("\t")[1])
    for ln in open(v04_bed, "r", encoding="utf-8")
    if ln.strip()
)
if v04_bp < 1400000:
    raise RuntimeError(f"Expected >= 1.4 Mbp HG008 v0.4 benchmark span in chr20:10-11.5M, got {v04_bp}")

# Verify >50 kbp ultra-long reads overhanging 50 kbp tile boundaries inside [10000000, 11500000]
ul_gt50k = 0
ul_tile_overhangs = 0
max_aln = 0
proc = subprocess.Popen(["samtools", "view", "-F", "2308", ul_bam], stdout=subprocess.PIPE, text=True)
assert proc.stdout is not None
for ln in proc.stdout:
    f = ln.split("\t")
    pos0 = int(f[3]) - 1
    alen = sum(int(n) for n, op in cigar_re.findall(f[5]) if op in "MDN=X")
    end0 = pos0 + alen
    if alen > max_aln:
        max_aln = alen
    if alen >= 50000:
        ul_gt50k += 1
        first_tile_seam = ((max(pos0, 10000000) // 50000) + 1) * 50000
        if 10050000 <= first_tile_seam <= 11450000 and pos0 < first_tile_seam < end0:
            ul_tile_overhangs += 1
if proc.wait() != 0:
    raise RuntimeError(f"samtools view failed on {ul_bam}")

if ul_gt50k < 100 or ul_tile_overhangs < 100:
    raise RuntimeError(
        f"HG002 ONT-UL >50 kbp tile-overhang check failed: gt50k={ul_gt50k}, overhangs={ul_tile_overhangs}"
    )

# Verify HG003 ONT-UL reads & >=50 kbp presence
hg003_ul_tot = 0
hg003_ul_gt50k = 0
proc3 = subprocess.Popen(["samtools", "view", "-F", "2308", hg003_ul_bam], stdout=subprocess.PIPE, text=True)
assert proc3.stdout is not None
for ln in proc3.stdout:
    hg003_ul_tot += 1
    f = ln.split("\t")
    alen = sum(int(n) for n, op in cigar_re.findall(f[5]) if op in "MDN=X")
    if alen >= 50000:
        hg003_ul_gt50k += 1
if proc3.wait() != 0 or hg003_ul_tot < 200 or hg003_ul_gt50k < 20:
    raise RuntimeError(f"HG003 ONT-UL check failed: total={hg003_ul_tot}, gt50k={hg003_ul_gt50k}")

# Verify all 4 positive HG008 V0.6 somatic SV windows carry reads in both Tumor & Normal + truth SV IDs
sv_win_counts = []
for ln in open(v06_win_bed, "r", encoding="utf-8"):
    if not ln.strip():
        continue
    c, s, e, nm = ln.rstrip("\n").split("\t")[:4]
    reg = f"{c}:{int(s) + 1}-{e}"
    nt = int(subprocess.check_output(["samtools", "view", "-c", "-F", "260", hg008_t_sv_bam, reg], text=True).strip())
    nn = int(subprocess.check_output(["samtools", "view", "-c", "-F", "260", hg008_n_sv_bam, reg], text=True).strip())
    if nt < 20 or nn < 20:
        raise RuntimeError(f"HG008 V0.6 SV window {nm} ({reg}) read count too low: T={nt}, N={nn}")
    sv_win_counts.append(f"{nm}:{nt}/{nn}")

sv_ids = {
    ln.split("\t")[2]
    for ln in gzip.open(v06_truth_vcf, "rt", encoding="utf-8")
    if ln and not ln.startswith("#")
}
want_sv_ids = {"SV_151", "SV_152", "SV_197", "SV_153", "SV_155"}
if not want_sv_ids.issubset(sv_ids):
    raise RuntimeError(f"HG008 V0.6 somatic SV truth missing expected IDs: got={sorted(sv_ids)}")

print(
    f"    Modality 16 ONT verified: hg008_v04_eval={v04_bp} bp, "
    f"HG002 ONT-UL >=50kbp={ul_gt50k} (overhangs={ul_tile_overhangs}, max={max_aln}bp), "
    f"HG003 ONT-UL={hg003_ul_tot}r (>=50kbp={hg003_ul_gt50k}), "
    f"HG008 V0.6 SV windows=[{', '.join(sv_win_counts)}] ({len(sv_ids)} truth SVs)"
)
PY

# -----------------------------------------------------------------------------
# Modality 17: NIST GIAB HG002 STAR Spliced mRNA-Seq (v120/rnaseq/)
# -----------------------------------------------------------------------------
echo "[5/6] Staging Modality 17 — NIST GIAB HG002 STAR Spliced mRNA-Seq (GM24385 & GM26105, chr20:10000000-11500000)..."

RNASEQ_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_RNAseq/AshkenazimTrio/HG002_NA24385_son/Google_Illumina/mRNA/alignments"
GM24385_BAM_NAME="hg002_gm24385.mrna.grch38.bam"
GM24385_BAI_SHA="e7a64836ce21c1a112d5b1598e791dd6721a586cebec325149604d2e0b1f801e"
GM26105_BAM_NAME="hg002_gm26105.mrna.grch38.bam"
GM26105_BAI_SHA="ea84ab3a045a45c91c0a7b94a1ddf32fa2a7b201402301a6c037e933887e7910"

stream_verified_bam_slice --threads 4 \
    "HG002_GM24385_STAR_mRNA_chr20_10_11p5M" \
    "$RNASEQ_BASE/$GM24385_BAM_NAME" \
    "$RNASEQ_BASE/${GM24385_BAM_NAME}.bai" \
    "$GM24385_BAI_SHA" \
    "$BAI_CACHE_DIR/${GM24385_BAM_NAME}.bai" \
    "$LR_REGION" \
    "$RNASEQ_DIR/GM24385.star.chr20_slice.bam"

stream_verified_bam_slice --threads 4 \
    "HG002_GM26105_STAR_mRNA_chr20_10_11p5M" \
    "$RNASEQ_BASE/$GM26105_BAM_NAME" \
    "$RNASEQ_BASE/${GM26105_BAM_NAME}.bai" \
    "$GM26105_BAI_SHA" \
    "$BAI_CACHE_DIR/${GM26105_BAM_NAME}.bai" \
    "$LR_REGION" \
    "$RNASEQ_DIR/GM26105.star.chr20_slice.bam"

python3 - \
    "$RNASEQ_DIR/GM24385.star.chr20_slice.bam" \
    "$RNASEQ_DIR/GM26105.star.chr20_slice.bam" \
    "$HIFI_DIR/eval.bed" \
    "$GIAB_REF" \
    "$RNASEQ_DIR/rnaseq_eval.bed" \
    "$RNASEQ_DIR/near_splice_eval.bed" <<'PY'
import re, subprocess, sys
from collections import Counter

gm24385_bam, gm26105_bam, hc_eval_bed, giab_ref, rnaseq_eval_out, near_splice_out = sys.argv[1:7]
cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
SLICE_START0 = 10000000
SLICE_END0 = 11500000

for b in (gm24385_bam, gm26105_bam):
    hdr = subprocess.check_output(["samtools", "view", "-H", b], text=True)
    if not any(ln.startswith("@SQ\t") and "SN:chr20" in ln and "LN:64444167" in ln for ln in hdr.splitlines()):
        raise RuntimeError(f"@SQ chr20 LN:64444167 check failed on {b}")
    if not any(ln.startswith("@PG\t") and "STAR" in ln for ln in hdr.splitlines()):
        raise RuntimeError(f"@PG STAR aligner provenance check failed on {b}")

def scan_rnaseq_bam(bam_p):
    cov10 = Counter()
    introns = Counter()
    tot_reads = 0
    spliced_reads = 0
    proc = subprocess.Popen(
        ["samtools", "view", "-F", "2308", bam_p, f"chr20:{SLICE_START0 + 1}-{SLICE_END0}"],
        stdout=subprocess.PIPE,
        text=True,
    )
    assert proc.stdout is not None
    for ln in proc.stdout:
        tot_reads += 1
        f = ln.split("\t")
        mapq = int(f[4])
        rpos1 = int(f[3])
        has_n = False
        for n_s, op in cigar_re.findall(f[5]):
            n = int(n_s)
            if op in "M=X":
                if mapq >= 20:
                    s0 = max(SLICE_START0, rpos1 - 1)
                    e0 = min(SLICE_END0, rpos1 - 1 + n)
                    if s0 < e0:
                        for b_idx in range(s0 // 10, ((e0 - 1) // 10) + 1):
                            cov10[b_idx] += 1
                rpos1 += n
            elif op == "D":
                rpos1 += n
            elif op == "N":
                has_n = True
                # STAR SJ.out.tab cols 2-3: 1-based closed [intron_start1, intron_end1]
                # (VarDict -i emits (intron_start1 - 1)-intron_end1, i.e. exon5p_end-intron_end1).
                intron_start1 = rpos1
                intron_end1 = rpos1 + n - 1
                if SLICE_START0 < intron_start1 <= intron_end1 <= SLICE_END0:
                    introns[(intron_start1, intron_end1)] += 1
                rpos1 += n
        if has_n:
            spliced_reads += 1
    if proc.wait() != 0:
        raise RuntimeError(f"samtools view failed on {bam_p}")
    return tot_reads, spliced_reads, cov10, introns

tot_24385, sp_24385, cov_24385, intr_24385 = scan_rnaseq_bam(gm24385_bam)
tot_26105, sp_26105, cov_26105, intr_26105 = scan_rnaseq_bam(gm26105_bam)
if tot_24385 < 5000 or sp_24385 < 1000 or tot_26105 < 5000 or sp_26105 < 1000:
    raise RuntimeError(
        f"GIAB STAR mRNA-Seq read/splice counts below floor: "
        f"GM24385=({tot_24385},{sp_24385}) GM26105=({tot_26105},{sp_26105})"
    )

# Verify canonical GT-AG / CT-AC splice donor-acceptor motifs on STAR 1-based closed introns
ref_slice = "".join(
    ln.strip().upper()
    for ln in subprocess.check_output(
        ["samtools", "faidx", giab_ref, f"chr20:{SLICE_START0 + 1}-{SLICE_END0}"], text=True
    ).splitlines()
    if not ln.startswith(">")
)
combined_introns = intr_24385 + intr_26105
hc_introns = [(s1, e1, c) for (s1, e1), c in sorted(combined_introns.items()) if c >= 3 and (e1 - s1 + 1) >= 20]
canonical_motifs = 0
for s1, e1, _ in hc_introns:
    off_s = s1 - (SLICE_START0 + 1)
    off_e = e1 - (SLICE_START0 + 1)
    donor = ref_slice[off_s : off_s + 2]
    acceptor = ref_slice[off_e - 1 : off_e + 1]
    if (donor == "GT" and acceptor == "AG") or (donor == "CT" and acceptor == "AC") or (donor == "GC" and acceptor == "AG") or (donor == "CT" and acceptor == "GC"):
        canonical_motifs += 1
if not hc_introns or canonical_motifs / len(hc_introns) < 0.90:
    raise RuntimeError(
        f"STAR SJ.out.tab 1-based closed intron motif check failed: canonical={canonical_motifs}/{len(hc_introns)}"
    )

def merge_intervals(ivs, gap=0):
    if not ivs:
        return []
    ivs_s = sorted(ivs)
    out = [[ivs_s[0][0], ivs_s[0][1]]]
    for s, e in ivs_s[1:]:
        if s <= out[-1][1] + gap:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out if s < e]

def intersect_sorted(a_ivs, b_ivs):
    res = []
    j = 0
    for s1, e1 in a_ivs:
        while j < len(b_ivs) and b_ivs[j][1] <= s1:
            j += 1
        k = j
        while k < len(b_ivs) and b_ivs[k][0] < e1:
            s, e = max(s1, b_ivs[k][0]), min(e1, b_ivs[k][1])
            if s < e:
                res.append((s, e))
            k += 1
    return res

hc_ivs = merge_intervals([
    (int(p[1]), int(p[2]))
    for ln in open(hc_eval_bed, "r", encoding="utf-8")
    if ln.strip() and not ln.startswith("#")
    for p in [ln.rstrip("\n").split("\t")]
    if p[0] == "chr20"
])

# Expressed exonic windows shared across GIAB HG002 STAR mRNA-Seq (DP >= 10 in both GM24385 & GM26105)
expr_bins = sorted(b for b in (set(cov_24385) & set(cov_26105)) if cov_24385[b] >= 10 and cov_26105[b] >= 10)
expr_ivs = [(s, e) for s, e in merge_intervals([(b * 10, (b + 1) * 10) for b in expr_bins], gap=20) if (e - s) >= 30]
rnaseq_eval_ivs = intersect_sorted(hc_ivs, expr_ivs)

# Exonic +-25 bp splice-boundary windows around observed STAR junctions intersected with rnaseq_eval_ivs
flank_raw = []
for s1, e1, _ in hc_introns:
    # 5' exon end is s1 - 1 (0-based [s1 - 26, s1 - 1]); 3' exon start is e1 + 1 (0-based [e1, e1 + 25])
    flank_raw.append((max(SLICE_START0, s1 - 26), max(SLICE_START0, s1 - 1)))
    flank_raw.append((min(SLICE_END0, e1), min(SLICE_END0, e1 + 25)))
near_splice_ivs = intersect_sorted(rnaseq_eval_ivs, merge_intervals(flank_raw))

if len(rnaseq_eval_ivs) < 20 or len(near_splice_ivs) < 15:
    raise RuntimeError(
        f"Modality 17 eval BED generation too sparse: rnaseq_eval={len(rnaseq_eval_ivs)}, near_splice={len(near_splice_ivs)}"
    )

with open(rnaseq_eval_out, "w", encoding="utf-8") as out:
    for s, e in rnaseq_eval_ivs:
        out.write(f"chr20\t{s}\t{e}\n")
with open(near_splice_out, "w", encoding="utf-8") as out:
    for s, e in near_splice_ivs:
        out.write(f"chr20\t{s}\t{e}\n")

rnaseq_bp = sum(e - s for s, e in rnaseq_eval_ivs)
near_bp = sum(e - s for s, e in near_splice_ivs)
print(
    f"    GIAB STAR mRNA-Seq verified: GM24385 reads={tot_24385} (spliced={sp_24385}), "
    f"GM26105 reads={tot_26105} (spliced={sp_26105}), canonical_SJ={canonical_motifs}/{len(hc_introns)}, "
    f"rnaseq_eval={len(rnaseq_eval_ivs)} ivs ({rnaseq_bp} bp), near_splice_eval={len(near_splice_ivs)} ivs ({near_bp} bp)"
)
PY

# -----------------------------------------------------------------------------
# Step 6: Write Pinned SHA-256 Manifest & Completion Stamp
# -----------------------------------------------------------------------------
echo "[6/6] Writing pinned SHA-256 manifest ($MANIFEST_FILE) & completion stamp..."
cat > "${MANIFEST_FILE}.tmp" <<EOF
# v1.2.0 5-Modality Real Public Sequencing Cohorts Pinned SHA-256 Manifest (${V120_SCHEMA_VERSION})
${SRR6109255_R1_SHA}	raw/ena/SRR6109255_1.fastq.gz
${SRR6109255_R2_SHA}	raw/ena/SRR6109255_2.fastq.gz
${SRR6109262_R1_SHA}	raw/ena/SRR6109262_1.fastq.gz
${SRR6109262_R2_SHA}	raw/ena/SRR6109262_2.fastq.gz
${SRR13224707_R1_SHA}	raw/ena/SRR13224707_1.range_0_8388607.fastq.gz
${SRR13224707_R2_SHA}	raw/ena/SRR13224707_2.range_0_10485759.fastq.gz
${SRR13224695_R1_SHA}	raw/ena/SRR13224695_1.range_0_8388607.fastq.gz
${SRR13224695_2_SHA}	raw/ena/SRR13224695_2.range_0_10485759.fastq.gz
${SRR13224675_R1_SHA}	raw/ena/SRR13224675_1.range_0_8388607.fastq.gz
${SRR13224675_R2_SHA}	raw/ena/SRR13224675_2.range_0_10485759.fastq.gz
${SRR15202213_R1_SHA}	raw/ena/SRR15202213_1.range_0_8388607.fastq.gz
${SRR15202213_R2_SHA}	raw/ena/SRR15202213_2.range_0_8388607.fastq.gz
${FFX_T_2H_BAI_SHA}	.bai_cache/FFX_IL_T_2h_1.bwa.dedup.bai
${FFX_N_2H_BAI_SHA}	.bai_cache/FFX_IL_N_2h_2.bwa.dedup.bai
${FFX_T_6H_BAI_SHA}	.bai_cache/FFX_IL_T_6h_1.bwa.dedup.bai
${FFX_N_6H_BAI_SHA}	.bai_cache/FFX_IL_N_6h_2.bwa.dedup.bai
${FFX_T_BAI_SHA}	.bai_cache/FFX_IL_T_24h_1.bwa.dedup.bai
${FFX_N_BAI_SHA}	.bai_cache/FFX_IL_N_24h_2.bwa.dedup.bai
${HIFI_BAI_SHA}	.bai_cache/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam.bai
${HG003_HIFI_BAI_SHA}	.bai_cache/HG003_PacBio-HiFi-Revio_20231031_46x_GRCh38-GIABv3.bam.bai
${HG008_T_HIFI_BAI_SHA}	.bai_cache/HG008-T_PacBio-HiFi-Revio_20240125_116x_GRCh38-GIABv3.bam.bai
${HG008_N_HIFI_BAI_SHA}	.bai_cache/HG008-N-P_PacBio-HiFi-Revio_20240125_35x_GRCh38-GIABv3.bam.bai
${HG008_T_ONT_BAI_SHA}	.bai_cache/HG008-T_GRCh38_GIABv3_ONT-R10.4.1-doradov0.3.4-5mCG-5hmC_63x_UCSC_20230905.bam.bai
${HG008_N_ONT_BAI_SHA}	.bai_cache/HG008-N-P_GRCh38-GIABv3_ONT-R1041-dorado_0.5.3_5mC_5hmC_41x.bam.bai
${HG002_UL_BAI_SHA}	.bai_cache/HG002_GRCh38_ONT-UL_UCSC_20200508.phased.bam.bai
${HG003_UL_BAI_SHA}	.bai_cache/HG003_GRCh38_ONT-UL_UCSC_20200508.bam.bai
${HG003_BENCH_BED_SHA}	raw/HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
${HG003_TRUTH_TBI_SHA}	raw/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
${GM24385_BAI_SHA}	.bai_cache/hg002_gm24385.mrna.grch38.bam.bai
${GM26105_BAI_SHA}	.bai_cache/hg002_gm26105.mrna.grch38.bam.bai
EOF
mv -f "${MANIFEST_FILE}.tmp" "$MANIFEST_FILE"
printf '%s\n' "$V120_SCHEMA_VERSION" > "$DONE_STAMP"

T1_MS="$(now_ms)"
ELAPSED_MS=$(( T1_MS - T0_MS ))
echo "================================================================================"
echo " v1.2.0 5-Modality Public Cohorts Ready ($OUT_DIR, ${ELAPSED_MS} ms)"
echo "================================================================================"
