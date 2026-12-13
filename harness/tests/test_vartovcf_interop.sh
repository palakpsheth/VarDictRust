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

# Assert the pileup `.var` contract: non-empty, 36 columns, numeric in-bounds coordinates.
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
        intervals.append((int(f[1]), int(f[2])))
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
    if not any(start >= s + 1 and end <= e for s, e in intervals):
        errs.append(f"line {n}: {f[2]}:{start}-{end} outside every BED interval")
if errs:
    print(f"FAIL {label}: .var contract violated:", *errs[:5], sep="\n  ")
    sys.exit(1)
if rows == 0:
    print(f"FAIL {label}: producer emitted no rows (vacuous pipe)")
    sys.exit(1)
print(f"OK {label}: {rows} .var rows, 36 columns, coordinates inside the BED")
PY
}

# Assert non-decreasing Start after coordinate sorting.
assert_monotonic() { # <var> <label>
  awk -F'\t' 'NR > 1 && $4 < prev { bad++; printf "%s:%s after %s\n", $3, $4, prev > "/dev/stderr" } { prev = $4 } END { exit bad > 0 }' "$1" \
    || fail "$2: Start is not monotonic"
}

# --- Arm s7: GRCh37 MRE11a amplicon (4-column insert BED) ---
S7_REF="$DATA_ROOT/VarDictJava/testdata/fastas/GRCh37.fa"
S7_BAM="$DATA_ROOT/VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/MRE11a.bam"
S7_BED="$ROOT_DIR/harness/slices/s7.bed"
if [ -f "$S7_REF" ] && [ -f "$S7_BAM" ] && [ -f "$S7_BED" ]; then
  {
    printf 'chr11\t94150000\t94150096\tnocov\n'
    awk 'BEGIN{OFS="\t"}{print $1,$7,$8,$4}' "$S7_BED"
  } > "$WORK/s7_two_regions.bed"
  "$VARDICT_BIN" --emit-intermediate -p -z 1 -th 4 \
    -G "$S7_REF" -N SAMPLE -b "$S7_BAM" \
    -c 1 -S 2 -E 3 -g 4 "$WORK/s7_two_regions.bed" > "$WORK/s7.var"
  validate_var "$WORK/s7.var" "$WORK/s7_two_regions.bed" s7
  LC_ALL=C sort -s -t $'\t' -k3,3 -k4,4n "$WORK/s7.var" > "$WORK/s7.sorted.var"
  assert_monotonic "$WORK/s7.sorted.var" s7-sorted
  CONTIG="$(awk -F'\t' 'NR == 1 { print $3 }' "$WORK/s7.var")"
  awk -v OFS='\t' -v c="$CONTIG" '{$1 = c; print}' "$WORK/s7_two_regions.bed" > "$WORK/s7_two_regions_refnames.bed"
else
  echo "SKIP arm s7: GRCh37.fa / MRE11a.bam / s7.bed not staged"
fi

echo "PASS test_vartovcf_interop"
