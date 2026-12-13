#!/usr/bin/env bash
# harness/tests/test_vartovcf_interop.sh
# Optional vartovcf/MutSeqR interop test (#213): --emit-intermediate -p pileup -> vartovcf --fill-gvcf.
# Runs every real-world arm whose inputs are staged; each arm skips cleanly when absent.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"
source "$ROOT_DIR/harness/lib/portable.sh"
ensure_g4_tools_path
DATA_ROOT="$(resolve_data_root "$ROOT_DIR")"
G4="$DATA_ROOT/scratch/g4"
VARDICT_BIN="${VARDICT_BIN:-$ROOT_DIR/target/release/vardictrust}"

skip() { echo "SKIP: $*"; exit 0; }
fail() { echo "FAIL: $*" >&2; exit 1; }

[ -x "$VARDICT_BIN" ] || skip "vardictrust binary not built ($VARDICT_BIN)"
command -v vartovcf >/dev/null 2>&1 || skip "vartovcf not installed (conda install -c bioconda vartovcf)"
command -v python3 >/dev/null 2>&1 || skip "python3 not available"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
ARMS_RUN=0
FIRST_GVCF=""

# Assert the pileup `.var` contract: non-empty, 36 columns, numeric in-bounds coordinates.
# <bed> must carry the reference's contig names (the vartovcf BED), so rows are matched to
# intervals by contig as well as coordinates.
validate_var() { # <var> <bed> <label>
  python3 - "$@" <<'PY'
import sys
var, bed, label = sys.argv[1:4]
intervals = []
with open(bed) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        intervals.append((f[0], int(f[1]), int(f[2])))
rows, errs = 0, []
for n, line in enumerate(open(var), 1):
    f = line.rstrip("\n").split("\t")
    rows += 1
    if len(f) != 36:
        errs.append(f"line {n}: {len(f)} columns, want 36")
        continue
    try:
        start, end = int(f[3]), int(f[4])
    except ValueError:
        errs.append(f"line {n}: non-numeric Start/End {f[3]!r}/{f[4]!r}")
        continue
    if start > end:
        errs.append(f"line {n}: Start {start} > End {end}")
    # Symbolic SVs are anchored in the region but their End is the last
    # deleted/duplicated/inverted base and may lie outside the BED.
    symbolic = f[6].startswith("<") and f[6].endswith(">")
    if symbolic:
        ok = any(c == f[2] and start >= s + 1 and start <= e for c, s, e in intervals)
    else:
        ok = any(c == f[2] and start >= s + 1 and end <= e for c, s, e in intervals)
    if not ok:
        errs.append(f"line {n}: {f[2]}:{start}-{end} outside every BED interval on that contig")
if errs:
    print(f"FAIL {label}: .var contract violated:", *errs[:5], sep="\n  ")
    sys.exit(1)
if rows == 0:
    print(f"FAIL {label}: producer emitted no rows (vacuous pipe)")
    sys.exit(1)
print(f"OK {label}: {rows} .var rows, 36 columns, coordinates inside the BED")
PY
}

# Assert non-decreasing Start per contig (the documented sort is contig-major: -k3,3 -k4,4n).
assert_monotonic() { # <var> <label>
  awk -F'\t' 'NR > 1 && $3 == prevc && $4 < prev { bad++; printf "%s:%s after %s\n", $3, $4, prev > "/dev/stderr" } { prevc = $3; prev = $4 } END { exit bad > 0 }' "$1" \
    || fail "$2: Start is not monotonic"
}

# Assert non-decreasing Start per contig for positive rows; pos-0 companion rows are
# deliberately ordered at origin_pos while printing Start=0, so they are exempt.
assert_monotonic_positive() { # <var> <label>
  awk -F'\t' 'NR > 1 && $4 > 0 {
      if ($3 == prevc && $4 < prev) { bad++; printf "%s:%s after %s\n", $3, $4, prev > "/dev/stderr" }
      prevc = $3; prev = $4
    } END { exit bad > 0 }' "$1" \
    || fail "$2: positive Start is not monotonic"
}

# Assert the gVCF contract: SITE_DP + CONTEXT_3mer on every record, non-decreasing POS,
# complete unique positions over every BED interval, consistent SITE_DP, valid GVCF_FILL.
validate_gvcf() { # <gvcf> <bed> <label> <min_fills>
  python3 - "$@" <<'PY'
import sys
gvcf, bed, label, min_fills = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
intervals = []
with open(bed) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        intervals.append((f[0], int(f[1]), int(f[2])))
records, errs = [], []
for line in open(gvcf):
    if line.startswith("#"):
        continue
    records.append(line.rstrip("\n").split("\t"))
if not records:
    print(f"FAIL {label}: gVCF has no records")
    sys.exit(1)
prev_pos, site_dp, unique, fills = {}, {}, {}, 0
for f in records:
    chrom, pos = f[0], int(f[1])
    if chrom in prev_pos and pos < prev_pos[chrom]:
        errs.append(f"{chrom}:{pos} out of order after {prev_pos[chrom]}")
    prev_pos[chrom] = pos
    keys = f[8].split(":")
    if "SITE_DP" not in keys:
        errs.append(f"{chrom}:{pos} FORMAT lacks SITE_DP")
    else:
        i = keys.index("SITE_DP")
        sample = f[9].split(":")
        v = sample[i] if i < len(sample) else "."
        if v in (".", ""):
            errs.append(f"{chrom}:{pos} SITE_DP missing")
        elif (chrom, pos) in site_dp and site_dp[(chrom, pos)] != v:
            errs.append(f"{chrom}:{pos} SITE_DP {v} != {site_dp[(chrom, pos)]} for another record")
        else:
            site_dp[(chrom, pos)] = v
    if "CONTEXT_3mer" not in f[7]:
        errs.append(f"{chrom}:{pos} INFO lacks CONTEXT_3mer")
    fill = ""
    for kv in f[7].split(";"):
        if kv.startswith("GVCF_FILL="):
            fill = kv.split("=", 1)[1]
    if fill:
        fills += 1
        if fill not in {"ROWS", "SPANNED", "NO_READS"}:
            errs.append(f"{chrom}:{pos} unknown GVCF_FILL={fill}")
    unique.setdefault(chrom, set()).add(pos)
for chrom, start, end in intervals:
    have = unique.get(chrom, set())
    missing = [p for p in range(start + 1, end + 1) if p not in have]
    if missing:
        errs.append(f"{chrom}:{start}-{end} missing {len(missing)} positions, first {missing[:3]}")
if fills < min_fills:
    errs.append(f"{fills} filled positions, expected at least {min_fills}")
if errs:
    print(f"FAIL {label}: gVCF contract violated:", *errs[:5], sep="\n  ")
    sys.exit(1)
print(f"OK {label}: {len(records)} gVCF records, {sum(len(s) for s in unique.values())} positions, {fills} fills")
PY
}

# Run one real-world arm end to end:
#   default compat + documented sort, default compat unsorted (must equal), --compat=v1.2 native sort.
run_arm() { # <label> <ref> <bam> <producer_bed> <sample> <min_fills>
  local label=$1 ref=$2 bam=$3 bed=$4 sample=$5 min_fills=$6
  [ -f "$ref.fai" ] || { echo "SKIP arm $label: $ref.fai not staged"; return 0; }
  ARMS_RUN=$((ARMS_RUN + 1))
  local var="$WORK/$label.var" sorted="$WORK/$label.sorted.var"
  local vcf="$WORK/$label.g.vcf" uvcf="$WORK/$label.unsorted.g.vcf" v12="$WORK/$label.v12.g.vcf"
  # vartovcf validates BED contigs against the reference: use the reference's own names.
  awk -v OFS='\t' 'NR == FNR { ref[$1] = 1; next }
    { c = $1
      if (!(c in ref)) { alt = (substr(c, 1, 3) == "chr") ? substr(c, 4) : "chr" c; if (alt in ref) c = alt }
      $1 = c; print }' "$ref.fai" "$bed" > "$WORK/$label.vtc.bed"
  "$VARDICT_BIN" --emit-intermediate -p -z 1 -th 4 \
    -G "$ref" -N "$sample" -b "$bam" -c 1 -S 2 -E 3 -g 4 "$bed" > "$var"
  validate_var "$var" "$WORK/$label.vtc.bed" "$label"
  LC_ALL=C sort -s -t $'\t' -k3,3 -k4,4n "$var" > "$sorted"
  assert_monotonic "$sorted" "$label-sorted"
  vartovcf --sample "$sample" --reference "$ref" --context-3mer --fill-gvcf \
    --fill-gvcf-bed "$WORK/$label.vtc.bed" --output "$vcf" < "$sorted" 2> "$WORK/$label.vartovcf.err" \
    || { cat "$WORK/$label.vartovcf.err" >&2; fail "$label: vartovcf exited non-zero on sorted input"; }
  validate_gvcf "$vcf" "$WORK/$label.vtc.bed" "$label-sorted" "$min_fills"
  [ -n "$FIRST_GVCF" ] || FIRST_GVCF="$vcf"
  vartovcf --sample "$sample" --reference "$ref" --context-3mer --fill-gvcf \
    --fill-gvcf-bed "$WORK/$label.vtc.bed" --output "$uvcf" < "$var" 2> "$WORK/$label.vartovcf_unsorted.err" \
    || { cat "$WORK/$label.vartovcf_unsorted.err" >&2; fail "$label: vartovcf exited non-zero on unsorted input"; }
  diff <(grep -v '^#' "$vcf") <(grep -v '^#' "$uvcf") > "$WORK/$label.order.diff" \
    || { head -5 "$WORK/$label.order.diff" >&2; fail "$label: gVCF content depends on input order"; }
  echo "OK $label: sorted == unsorted gVCF records"
  "$VARDICT_BIN" --emit-intermediate -p -z 1 -th 4 --compat=v1.2 \
    -G "$ref" -N "$sample" -b "$bam" -c 1 -S 2 -E 3 -g 4 "$bed" > "$WORK/$label.v12.var"
  assert_monotonic "$WORK/$label.v12.var" "$label-v1.2-native"
  vartovcf --sample "$sample" --reference "$ref" --context-3mer --fill-gvcf \
    --fill-gvcf-bed "$WORK/$label.vtc.bed" --output "$v12" < "$WORK/$label.v12.var" 2> "$WORK/$label.v12.err" \
    || { cat "$WORK/$label.v12.err" >&2; fail "$label: vartovcf exited non-zero on --compat=v1.2 output"; }
  validate_gvcf "$v12" "$WORK/$label.vtc.bed" "$label-v1.2" 0
  local psort="$WORK/$label.psort.var" pvcf="$WORK/$label.psort.g.vcf"
  "$VARDICT_BIN" --emit-intermediate -p -z 1 -th 4 --pileup-sort \
    -G "$ref" -N "$sample" -b "$bam" -c 1 -S 2 -E 3 -g 4 "$bed" > "$psort"
  assert_monotonic_positive "$psort" "$label-pileup-sort"
  vartovcf --sample "$sample" --reference "$ref" --context-3mer --fill-gvcf \
    --fill-gvcf-bed "$WORK/$label.vtc.bed" --output "$pvcf" < "$psort" 2> "$WORK/$label.psort.err" \
    || { cat "$WORK/$label.psort.err" >&2; fail "$label: vartovcf exited non-zero on --pileup-sort output"; }
  diff <(grep -v '^#' "$vcf") <(grep -v '^#' "$pvcf") > "$WORK/$label.psort.diff" \
    || { head -5 "$WORK/$label.psort.diff" >&2; fail "$label: --pileup-sort gVCF differs from externally sorted gVCF"; }
  echo "OK $label: --pileup-sort gVCF == sorted gVCF"
}

# --- Arm s7: GRCh37 MRE11a amplicon (4-column insert BED + a no-coverage interval) ---
S7_REF="$DATA_ROOT/VarDictJava/testdata/fastas/GRCh37.fa"
S7_BAM="$DATA_ROOT/VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/MRE11a.bam"
S7_BED="$ROOT_DIR/harness/slices/s7.bed"
if [ -f "$S7_REF" ] && [ -f "$S7_BAM" ] && [ -f "$S7_BED" ]; then
  {
    printf 'chr11\t94150000\t94150096\tnocov\n'
    awk 'BEGIN{OFS="\t"}{print $1,$7,$8,$4}' "$S7_BED"
  } > "$WORK/s7_two_regions.bed"
  run_arm s7 "$S7_REF" "$S7_BAM" "$WORK/s7_two_regions.bed" SAMPLE 1
else
  echo "SKIP arm s7: GRCh37.fa / MRE11a.bam / s7.bed not staged"
fi

# --- Arm hg008: GIAB HG008 normal WGS slice (GRCh38 GIABv3), first interval ---
HG008_REF="$G4/ref/giabv3/GRCh38_GIABv3.fasta"
HG008_BAM="$G4/hg008/HG008-N.slice.bam"
HG008_BED="$G4/hg008/slices.bed"
if [ -f "$HG008_REF" ] && [ -f "$HG008_BAM" ] && [ -f "$HG008_BED" ]; then
  head -1 "$HG008_BED" > "$WORK/hg008_1.bed"
  run_arm hg008 "$HG008_REF" "$HG008_BAM" "$WORK/hg008_1.bed" HG008N 1
  if [ -f "$HG008_REF" ] && [ -f "$HG008_BAM" ] && [ -f "$HG008_BED" ]; then
    awk -F'\t' '!seen[$1]++ { print; if (++n == 2) exit }' "$HG008_BED" > "$WORK/hg008_2contig.bed"
    if [ "$(cut -f1 "$WORK/hg008_2contig.bed" | sort -u | wc -l)" -eq 2 ]; then
      "$VARDICT_BIN" --emit-intermediate -p -z 1 -th 4 --pileup-sort \
        -G "$HG008_REF" -N HG008N -b "$HG008_BAM" -c 1 -S 2 -E 3 -g 4 "$WORK/hg008_2contig.bed" > "$WORK/hg008_2contig.var"
      python3 - "$WORK/hg008_2contig.var" "$WORK/hg008_2contig.bed" <<'PY'
import sys
rows, bed = sys.argv[1], sys.argv[2]
want = []
for line in open(bed):
    if line.strip() and not line.startswith("#"):
        c = line.split("\t")[0]
        if c not in want:
            want.append(c)
seen, errs, prev_c, prev_s = [], [], None, 0
for n, line in enumerate(open(rows), 1):
    f = line.rstrip("\n").split("\t")
    c, s = f[2], int(f[3])
    if not seen or seen[-1] != c:
        seen.append(c)
    if s > 0:
        if c == prev_c and s < prev_s:
            errs.append(f"line {n}: {c}:{s} after {prev_s}")
        prev_c, prev_s = c, s
if seen != want:
    errs.append(f"contig blocks {seen} != BED order {want}")
if errs:
    print("FAIL two-contig:", *errs[:5], sep="\n  "); sys.exit(1)
print(f"OK two-contig: {len(seen)} contig blocks in BED order")
PY
    else
      echo "SKIP two-contig: HG008 BED has <2 contigs"
    fi
  else
    echo "SKIP two-contig: HG008 data not staged"
  fi
else
  echo "SKIP arm hg008: GIABv3 reference / HG008-N.slice.bam / slices.bed not staged"
fi

# --- Arm seqc2: FDA SEQC2 HCC1395 tumor slice (GRCh38 d1vd1), first 5 kb ---
SEQC2_REF="$G4/ref/d1vd1/GRCh38.d1.vd1.fa"
SEQC2_BAM="$G4/seqc2/HCC1395.bam"
SEQC2_BED="$G4/seqc2/slices.bed"
if [ -f "$SEQC2_REF" ] && [ -f "$SEQC2_BAM" ] && [ -f "$SEQC2_BED" ]; then
  awk 'BEGIN{OFS="\t"} NR == 1 { print $1, $2, $2 + 5000, $4 }' "$SEQC2_BED" > "$WORK/seqc2_5k.bed"
  run_arm seqc2 "$SEQC2_REF" "$SEQC2_BAM" "$WORK/seqc2_5k.bed" HCC1395 1
else
  echo "SKIP arm seqc2: d1vd1 reference / HCC1395.bam / slices.bed not staged"
fi

# --- Arm qia: Wave-4 QIAseq SPE amplicon (GRCh38 d1vd1), first 5 primer pairs as insert BED ---
QIA_REF="$G4/ref/d1vd1/GRCh38.d1.vd1.fa"
QIA_BAM="$G4/wave4/bam/SampleA_QGN1.bam"
QIA_BED="$G4/wave4/beds/qiaseq_spe_grch38.amp8.bed"
if [ -f "$QIA_REF" ] && [ -f "$QIA_BAM" ] && [ -f "$QIA_BED" ]; then
  awk 'BEGIN{OFS="\t"} NR <= 5 { print $1, $7, $8, $4 }' "$QIA_BED" > "$WORK/qia_ins.bed"
  run_arm qia "$QIA_REF" "$QIA_BAM" "$WORK/qia_ins.bed" SampleA 1
else
  echo "SKIP arm qia: d1vd1 reference / SampleA_QGN1.bam / qiaseq_spe_grch38.amp8.bed not staged"
fi

[ "$ARMS_RUN" -gt 0 ] || { echo "SKIP: no real-world arm staged"; exit 0; }

# Optional MutSeqR read of any arm's gVCF: only when Rscript and the Bioconductor package are installed.
if command -v Rscript >/dev/null 2>&1 \
   && Rscript -e 'quit(status = !requireNamespace("MutSeqR", quietly = TRUE))' 2>/dev/null; then
  Rscript -e 'm <- MutSeqR::import_vcf_data(commandArgs(TRUE)[1]); stopifnot(nrow(m) > 0)' "$FIRST_GVCF"
  echo "OK MutSeqR: import_vcf_data read $(basename "$FIRST_GVCF")"
else
  echo "SKIP: MutSeqR not installed (optional read check)"
fi

echo "PASS test_vartovcf_interop"
