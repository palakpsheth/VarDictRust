#!/usr/bin/env bash
# harness/recertify.sh — Full release parity recertification & evidence updater
# Governed by rewrites.bio Manifesto §0, §0b, §5 and AGENTS.md §15.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
source "$SCRIPT_DIR/lib/portable.sh"
cd "$ROOT_DIR"

DRY_RUN=0
if [[ "${1:-}" == "--dry-run" ]]; then
    DRY_RUN=1
    shift
fi

DATA_ROOT="$(resolve_data_root "$ROOT_DIR")"
export DATA_ROOT

if [[ "$DATA_ROOT" != "$ROOT_DIR" ]] \
   && [[ ! ( "$ROOT_DIR/scratch" -ef "$DATA_ROOT/scratch" || "$ROOT_DIR/scratch/g4" -ef "$DATA_ROOT/scratch/g4" ) ]]; then
    link_if_missing() {
        local src="$1" dst="$2"
        if [[ ! -e "$dst" ]]; then
            [[ -L "$dst" ]] && rm -f "$dst"
            ln -s "$src" "$dst"
        fi
    }
    mkdir -p "$ROOT_DIR/scratch/g4"
    [[ ! -d "$DATA_ROOT/scratch/golden-store" ]] \
      || link_if_missing "$DATA_ROOT/scratch/golden-store" "$ROOT_DIR/scratch/golden-store"
    for sub in ref multimodal truth_cache wave4 v120; do
        [[ ! -e "$DATA_ROOT/scratch/g4/$sub" ]] \
          || link_if_missing "$DATA_ROOT/scratch/g4/$sub" "$ROOT_DIR/scratch/g4/$sub"
    done
    for sub in amplicon hg002 hg008 seqc2; do
        if [[ -d "$DATA_ROOT/scratch/g4/$sub" ]] && [[ ! "$ROOT_DIR/scratch/g4/$sub" -ef "$DATA_ROOT/scratch/g4/$sub" ]]; then
            mkdir -p "$ROOT_DIR/scratch/g4/$sub"
            for item in "$DATA_ROOT/scratch/g4/$sub"/*; do
                [[ -e "$item" ]] || continue
                base_item="$(basename "$item")"
                [[ "$base_item" == "cmp"* || "$base_item" == "truth" ]] && continue
                link_if_missing "$item" "$ROOT_DIR/scratch/g4/$sub/$base_item"
            done
            if [[ -d "$DATA_ROOT/scratch/g4/$sub/truth" ]] && [[ ! "$ROOT_DIR/scratch/g4/$sub/truth" -ef "$DATA_ROOT/scratch/g4/$sub/truth" ]]; then
                mkdir -p "$ROOT_DIR/scratch/g4/$sub/truth"
                for titem in "$DATA_ROOT/scratch/g4/$sub/truth"/*.vcf.gz*; do
                    [[ -e "$titem" ]] || continue
                    tbase="$(basename "$titem")"
                    link_if_missing "$titem" "$ROOT_DIR/scratch/g4/$sub/truth/$tbase"
                done
            fi
        fi
    done
fi

if ! command -v rtg &>/dev/null || ! command -v bcftools &>/dev/null; then
    export PATH="$G4_TOOLS_BIN:$PATH"
fi

ts() { date '+[%H:%M:%S]'; }
RECERT_T0=$SECONDS
echo "================================================================================"
echo " VarDictRust Live Dual-Engine Release Parity Recertification"
echo "================================================================================"

HG002_EVAL_BED_SHA256="df8cc38f4a269c0923120abf1d4f4429fc2fc92e55e6a5eda23468b5ec6e1bb1"
HG002_EVAL_BED="${HG002_EVAL_BED_OVERRIDE:-$ROOT_DIR/scratch/g4/hg002/eval.bed}"
if [[ ! -f "$HG002_EVAL_BED" && -f "$DATA_ROOT/scratch/g4/hg002/eval.bed" ]]; then
    HG002_EVAL_BED="$DATA_ROOT/scratch/g4/hg002/eval.bed"
fi
if [[ -f "$HG002_EVAL_BED" ]]; then
    bed_sha="$(portable_sha256 "$HG002_EVAL_BED")"
    bed_bytes="$(portable_filesize "$HG002_EVAL_BED")"
    echo "$(ts) [Input Check] scratch/g4/hg002/eval.bed: size_bytes=${bed_bytes} sha256=${bed_sha} MIN_VARIANTS=227562"
    if [[ "$bed_sha" != "$HG002_EVAL_BED_SHA256" && "${RECERTIFY_NEW_INPUTS:-0}" != "1" ]]; then
        echo "ERROR: input SHA-256 mismatch on scratch/g4/hg002/eval.bed (got $bed_sha, expected $HG002_EVAL_BED_SHA256). Set RECERTIFY_NEW_INPUTS=1 to authorize new inputs." >&2
        exit 1
    fi
else
    echo "$(ts) [Input Check] scratch/g4/hg002/eval.bed: pinned sha256=${HG002_EVAL_BED_SHA256} MIN_VARIANTS=227562"
fi

if [[ "${RECERTIFY_NEW_INPUTS:-0}" != "1" ]]; then
    python3 - "${RECERTIFY_EVIDENCE_DIR:-$ROOT_DIR/benchmarks/evidence}" "$ROOT_DIR/scratch/golden-store/.shacache.json" <<'PY'
import hashlib, json, pathlib, sys

shacache = {}
cache_path = pathlib.Path(sys.argv[2])
if cache_path.is_file():
    try:
        shacache = json.loads(cache_path.read_text(encoding="utf-8"))
    except Exception:
        shacache = {}

memo = {}

def sha256_file(path: pathlib.Path) -> str:
    rp = path.resolve()
    if rp in memo:
        return memo[rp]
    st = rp.stat()
    k = f"{rp}|{st.st_size}|{st.st_mtime_ns}|{st.st_ctime_ns}"
    if k in shacache:
        memo[rp] = shacache[k]
        return shacache[k]
    h = hashlib.sha256()
    with rp.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    digest = h.hexdigest()
    memo[rp] = digest
    return digest

ev_dir = pathlib.Path(sys.argv[1])
for jf in sorted(ev_dir.glob("*.json")):
    try:
        data = json.loads(jf.read_text(encoding="utf-8"))
    except Exception:
        continue
    for inp in data.get("inputs") or []:
        p = pathlib.Path(inp.get("path", ""))
        want = inp.get("sha256", "")
        if p.is_file() and want:
            got = sha256_file(p)
            if got != want:
                sys.stderr.write(
                    f"ERROR: input SHA-256 mismatch for {p} in {jf.name}: got {got}, expected {want}. "
                    "Set RECERTIFY_NEW_INPUTS=1 to authorize new inputs.\n"
                )
                sys.exit(1)
PY
fi

if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "$(ts) [Dry Run] Input SHA-256 verification and recertification plan passed (MIN_VARIANTS=227562)."
    exit 0
fi

echo "$(ts) [Recertify 1/5] Building release binary..."
cargo build --release -p vardictrust
export VARDICT_BIN="$ROOT_DIR/target/release/vardictrust"

echo "$(ts) [Recertify 2/5] Materializing reference FASTAs..."
python3 "$ROOT_DIR/harness/convert_fastas.py"

FP=$(bash "$ROOT_DIR/harness/engine_fingerprint.sh")
PERF_FP=$(bash "$ROOT_DIR/harness/engine_fingerprint.sh" --perf)
echo "$(ts) Current Engine Fingerprint: $FP (perf_fingerprint: $PERF_FP)"
export GOLDEN_RUN_ID="recertify-$(date +%s)"

needs_stamp() {
    local name="$1"
    python3 - "${RECERTIFY_EVIDENCE_DIR:-$ROOT_DIR/benchmarks/evidence}/${name}.json" "$FP" "$name" <<'PY'
import hashlib, json, os, pathlib, sys

def inputs_match(d: dict, allow_empty: bool = False) -> bool:
    inputs = d.get("inputs")
    if not isinstance(inputs, list):
        return False
    if not inputs:
        return allow_empty
    for inp in inputs:
        if not isinstance(inp, dict):
            return False
        p_str = inp.get("path", "")
        want = inp.get("sha256", "")
        want_sz = inp.get("size_bytes")
        if not p_str or not want:
            return False
        p = pathlib.Path(p_str)
        if not p.is_file():
            return False
        if want_sz is not None and p.stat().st_size != want_sz:
            return False
        h = hashlib.sha256()
        with p.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != want:
            return False
    return True

p, fp, name = sys.argv[1], sys.argv[2], sys.argv[3]
if os.environ.get("RECERTIFY_NEW_INPUTS") == "1":
    sys.exit(0)
try:
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
except Exception:
    sys.exit(0)
allow_empty = name in ("perf-budget", "musl-ci")
if (
    d.get("fingerprint") == fp
    and d.get("result") in ("MATCH", "EQUAL", "PASS")
    and inputs_match(d, allow_empty=allow_empty)
):
    sys.exit(1)
sys.exit(0)
PY
}

MEDIA_STACK_LIFECYCLE_SCRIPT="${MEDIA_STACK_LIFECYCLE_SCRIPT:-$HOME/Documents/media_stack_lifecycle.py}"
MEDIA_STACK_PYTHON="${MEDIA_STACK_PYTHON:-$HOME/Documents/venv/bin/python}"
MEDIA_STACK_MINIMAL_ACTIVE=0
run_media_stack_hook() {
    if [[ -f "$MEDIA_STACK_LIFECYCLE_SCRIPT" ]]; then
        local py="python3"
        [[ -x "$MEDIA_STACK_PYTHON" ]] && py="$MEDIA_STACK_PYTHON"
        "$py" "$MEDIA_STACK_LIFECYCLE_SCRIPT" "$1"
    fi
}
cleanup_media_stack_on_exit() {
    local rc=$?
    trap - EXIT
    if [[ "$MEDIA_STACK_MINIMAL_ACTIVE" -eq 1 ]]; then
        run_media_stack_hook up || true
        MEDIA_STACK_MINIMAL_ACTIVE=0
    fi
    return "$rc"
}
restore_media_stack_up() {
    if [[ "$MEDIA_STACK_MINIMAL_ACTIVE" -eq 1 ]]; then
        run_media_stack_hook up || return $?
        MEDIA_STACK_MINIMAL_ACTIVE=0
        trap - EXIT
    fi
}
ensure_media_stack_minimal() {
    if [[ "$MEDIA_STACK_MINIMAL_ACTIVE" -eq 0 && -f "$MEDIA_STACK_LIFECYCLE_SCRIPT" ]]; then
        MEDIA_STACK_MINIMAL_ACTIVE=1
        trap 'cleanup_media_stack_on_exit' EXIT
        run_media_stack_hook minimal || return $?
    fi
}

# Verify scale.json is valid under either FP or PERF_FP; if stale, run scale_bench.sh under media_stack minimal
if python3 - "${RECERTIFY_EVIDENCE_DIR:-$ROOT_DIR/benchmarks/evidence}/scale.json" "$FP" "$PERF_FP" <<'PY'
import hashlib, json, os, pathlib, sys

def inputs_match(d: dict) -> bool:
    inputs = d.get("inputs")
    if not isinstance(inputs, list) or not inputs:
        return False
    for inp in inputs:
        if not isinstance(inp, dict):
            return False
        p_str = inp.get("path", "")
        want = inp.get("sha256", "")
        want_sz = inp.get("size_bytes")
        if not p_str or not want:
            return False
        p = pathlib.Path(p_str)
        if not p.is_file():
            return False
        if want_sz is not None and p.stat().st_size != want_sz:
            return False
        h = hashlib.sha256()
        with p.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != want:
            return False
    return True

p, fp, perf = sys.argv[1], sys.argv[2], sys.argv[3]
if os.environ.get("RECERTIFY_NEW_INPUTS") == "1":
    sys.exit(1)
try:
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
except Exception:
    sys.exit(1)
x = d.get("extra") or {}
ok = (
    (d.get("fingerprint") == fp or x.get("perf_fingerprint") == perf)
    and d.get("result") in ("MATCH", "EQUAL", "PASS")
    and x.get("pass") is True
    and bool(x.get("certifying"))
    and x.get("P", 0) >= 4
    and x.get("bar", 0) >= 2.4
    and inputs_match(d)
)
sys.exit(0 if ok else 1)
PY
then
    echo "$(ts) [REUSE] scale.json: certified under perf_fingerprint $PERF_FP"
else
    echo "$(ts) [RUN] scale.json: perf_fingerprint changed ($PERF_FP); running 24-cell scale benchmark..."
    ensure_media_stack_minimal
    if [[ -f scratch/chr1/HG002.chr1.bam && -f scratch/chr1/chr1.bed ]]; then
        SCALE_BAM="scratch/chr1/HG002.chr1.bam"
        SCALE_BED="scratch/chr1/chr1.bed"
        SCALE_SAMPLE="HG002"
    elif [[ -f scratch/g4/seqc2/HCC1395.bam && -f scratch/g4/seqc2/exome.engine.bed ]]; then
        SCALE_BAM="scratch/g4/seqc2/HCC1395.bam"
        SCALE_BED="scratch/g4/seqc2/exome.engine.bed"
        SCALE_SAMPLE="HCC1395"
    else
        SCALE_BAM="$DATA_ROOT/scratch/g4/seqc2/HCC1395.bam"
        SCALE_BED="$DATA_ROOT/scratch/g4/seqc2/exome.engine.bed"
        SCALE_SAMPLE="HCC1395"
    fi
    EST_MIN=55 bash "$ROOT_DIR/harness/courtesy.sh" bash "$ROOT_DIR/harness/scale_bench.sh" \
      scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa \
      "$SCALE_BAM" \
      "$SCALE_BED" \
      "$SCALE_SAMPLE" scratch/g4/scale
    python3 "$ROOT_DIR/harness/record_evidence.py" scale PASS scratch/g4/scale \
      -- bash harness/scale_bench.sh scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa "$SCALE_BAM" "$SCALE_BED" "$SCALE_SAMPLE" scratch/g4/scale
fi

echo "$(ts) [Recertify 3/5] Running live dual-engine regression & cohort certification suites..."
ran_perf_target=0
if needs_stamp "amplicon-tier2"; then
    ensure_media_stack_minimal
    ran_perf_target=1
    step_t0=$SECONDS
    echo "$(ts) [RUN] amplicon-tier2: Certifying Targeted Amplicon Tier-2..."
    KEEP_DIR=scratch/g4/amplicon/cmp MIN_VARIANTS=2 bash harness/compare.sh \
      scratch/g4/amplicon/ref.fa \
      scratch/g4/amplicon/amplicon.bam \
      scratch/g4/amplicon/correct_8columns_amplicon.bed \
      SAMPLE -a 10:0.95 -th 8
    python3 harness/record_evidence.py amplicon-tier2 MATCH scratch/g4/amplicon/cmp \
      -- env KEEP_DIR=scratch/g4/amplicon/cmp MIN_VARIANTS=2 bash harness/compare.sh scratch/g4/amplicon/ref.fa scratch/g4/amplicon/amplicon.bam scratch/g4/amplicon/correct_8columns_amplicon.bed SAMPLE -a 10:0.95 -th 8
    echo "$(ts) [DONE] amplicon-tier2 ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] amplicon-tier2: already certified for $FP"
fi

if needs_stamp "hg008-tier2" || needs_stamp "hg008-truth"; then
    ensure_media_stack_minimal
    ran_perf_target=1
    step_t0=$SECONDS
    echo "$(ts) [RUN] hg008-tier2 & hg008-truth: Certifying GIAB HG008 Somatic..."
    KEEP_DIR=scratch/g4/hg008/cmp MIN_VARIANTS=18426 bash harness/compare.sh \
      scratch/g4/ref/giabv3/GRCh38_GIABv3.fa \
      "scratch/g4/hg008/HG008-T.slice.bam|scratch/g4/hg008/HG008-N.slice.bam" \
      scratch/g4/hg008/engine.bed \
      "HG008-T|HG008-N" -th 4
    python3 harness/record_evidence.py hg008-tier2 MATCH scratch/g4/hg008/cmp \
      -- env KEEP_DIR=scratch/g4/hg008/cmp MIN_VARIANTS=18426 bash harness/compare.sh scratch/g4/ref/giabv3/GRCh38_GIABv3.fa "scratch/g4/hg008/HG008-T.slice.bam|scratch/g4/hg008/HG008-N.slice.bam" scratch/g4/hg008/engine.bed "HG008-T|HG008-N" -th 4
    bash harness/concordance_pair.sh hg008-truth \
      scratch/g4/hg008/cmp/java.vcf \
      scratch/g4/hg008/cmp/rust.vcf \
      scratch/g4/hg008/truth/HG008-T_somatic_smvar_benchmark_v0.3_tumorvariants.vcf.gz \
      scratch/g4/hg008/eval.bed \
      scratch/g4/ref/giabv3/GRCh38_GIABv3.sdf \
      scratch/g4/hg008/truth \
      HG008-T \
      scratch/g4/hg008/cmp/cpp.vcf
    echo "$(ts) [DONE] hg008-tier2 & hg008-truth ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] hg008-tier2 & hg008-truth: already certified for $FP"
fi

if needs_stamp "seqc2-slices-tier2"; then
    ensure_media_stack_minimal
    step_t0=$SECONDS
    echo "$(ts) [RUN] seqc2-slices-tier2: Certifying SEQC2 Somatic Slices..."
    KEEP_DIR=scratch/g4/seqc2/cmp-slices MIN_VARIANTS=4151 bash harness/compare.sh \
      scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa \
      "scratch/g4/seqc2/HCC1395.bam|scratch/g4/seqc2/HCC1395BL.bam" \
      scratch/g4/seqc2/slices.engine.bed \
      "HCC1395|HCC1395BL" -th 8
    python3 harness/record_evidence.py seqc2-slices-tier2 MATCH scratch/g4/seqc2/cmp-slices \
      -- env KEEP_DIR=scratch/g4/seqc2/cmp-slices MIN_VARIANTS=4151 bash harness/compare.sh scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa "scratch/g4/seqc2/HCC1395.bam|scratch/g4/seqc2/HCC1395BL.bam" scratch/g4/seqc2/slices.engine.bed "HCC1395|HCC1395BL" -th 8
    echo "$(ts) [DONE] seqc2-slices-tier2 ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] seqc2-slices-tier2: already certified for $FP"
fi

if needs_stamp "seqc2-exome-tier2" || needs_stamp "seqc2-truth"; then
    ensure_media_stack_minimal
    ran_perf_target=1
    step_t0=$SECONDS
    echo "$(ts) [RUN] seqc2-exome-tier2 & seqc2-truth: Certifying SEQC2 Somatic Exome..."
    KEEP_DIR=scratch/g4/seqc2/cmp-exome MIN_VARIANTS=623444 bash harness/compare.sh \
      scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa \
      "scratch/g4/seqc2/HCC1395.bam|scratch/g4/seqc2/HCC1395BL.bam" \
      scratch/g4/seqc2/exome.engine.bed \
      "HCC1395|HCC1395BL" -th 4
    python3 harness/record_evidence.py seqc2-exome-tier2 MATCH scratch/g4/seqc2/cmp-exome \
      -- env KEEP_DIR=scratch/g4/seqc2/cmp-exome MIN_VARIANTS=623444 bash harness/compare.sh scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa "scratch/g4/seqc2/HCC1395.bam|scratch/g4/seqc2/HCC1395BL.bam" scratch/g4/seqc2/exome.engine.bed "HCC1395|HCC1395BL" -th 4
    bash harness/concordance_pair.sh seqc2-truth \
      scratch/g4/seqc2/cmp-exome/java.vcf \
      scratch/g4/seqc2/cmp-exome/rust.vcf \
      scratch/g4/seqc2/truth/truth.vcf.gz \
      scratch/g4/seqc2/eval.bed \
      scratch/g4/ref/d1vd1/GRCh38.d1.vd1.sdf \
      scratch/g4/seqc2/truth \
      HCC1395 \
      scratch/g4/seqc2/cmp-exome/cpp.vcf
    echo "$(ts) [DONE] seqc2-exome-tier2 & seqc2-truth ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] seqc2-exome-tier2 & seqc2-truth: already certified for $FP"
fi

if needs_stamp "hg002-tier2" || needs_stamp "hg002-truth"; then
    ensure_media_stack_minimal
    ran_perf_target=1
    step_t0=$SECONDS
    echo "$(ts) [RUN] hg002-tier2 & hg002-truth: Certifying GIAB HG002..."
    KEEP_DIR=scratch/g4/hg002/cmp MIN_VARIANTS=227562 bash harness/compare.sh \
      scratch/g4/ref/giabv3/GRCh38_GIABv3.fasta \
      scratch/g4/hg002/HG002.chr20.bam \
      scratch/g4/hg002/eval.bed \
      HG002 -f 0.01 -th 8
    python3 harness/record_evidence.py hg002-tier2 MATCH scratch/g4/hg002/cmp \
      -- env KEEP_DIR=scratch/g4/hg002/cmp MIN_VARIANTS=227562 bash harness/compare.sh scratch/g4/ref/giabv3/GRCh38_GIABv3.fasta scratch/g4/hg002/HG002.chr20.bam scratch/g4/hg002/eval.bed HG002 -f 0.01 -th 8
    bash harness/concordance_germline.sh hg002-truth \
      scratch/g4/hg002/cmp/java.vcf \
      scratch/g4/hg002/cmp/rust.vcf \
      scratch/g4/hg002/truth/truth.vcf.gz \
      scratch/g4/hg002/eval.bed \
      scratch/g4/ref/giabv3/GRCh38_GIABv3.sdf \
      scratch/g4/hg002/truth \
      HG002 \
      scratch/g4/hg002/cmp/cpp.vcf
    echo "$(ts) [DONE] hg002-tier2 & hg002-truth ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] hg002-tier2 & hg002-truth: already certified for $FP"
fi

if needs_stamp "hg008-cram-twin"; then
    ensure_media_stack_minimal
    ran_perf_target=1
    step_t0=$SECONDS
    echo "$(ts) [RUN] hg008-cram-twin: Certifying HG008 CRAM Twin..."
    KEEP_DIR=scratch/g4/hg008/cram CMP_TIMEOUT=12h bash harness/cram_twin.sh
    python3 harness/record_evidence.py \
      --input scratch/g4/ref/giabv3/GRCh38_GIABv3.fa \
      --input scratch/g4/hg008/HG008-T.slice.cram \
      --input scratch/g4/hg008/HG008-N.slice.cram \
      --input scratch/g4/hg008/HG008-T.slice.bam \
      --input scratch/g4/hg008/HG008-N.slice.bam \
      --input scratch/g4/hg008/engine.bed \
      hg008-cram-twin MATCH scratch/g4/hg008/cram \
      -- env KEEP_DIR=scratch/g4/hg008/cram CMP_TIMEOUT=12h bash harness/cram_twin.sh
    echo "$(ts) [DONE] hg008-cram-twin ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] hg008-cram-twin: already certified for $FP"
fi

if needs_stamp "extended-coverage-tier2"; then
    ensure_media_stack_minimal
    echo "$(ts) [RUN] extended-coverage-tier2: Running Extended Coverage Suite (17 modalities)..."
    bash "$ROOT_DIR/harness/run_extended_coverage.sh"
else
    echo "$(ts) [REUSE] extended-coverage-tier2: already certified for $FP"
fi

if [ ! -d "$DATA_ROOT/scratch/g4/multimodal" ]; then
    echo "ERROR: scratch/g4/multimodal is required for full recertification." >&2
    exit 1
fi
if needs_stamp "multimodal-slices-tier2"; then
    ensure_media_stack_minimal
    echo "$(ts) [RUN] multimodal-slices-tier2: Running Multi-Modal Multi-Slice Suite (18 biological slices)..."
    bash "$ROOT_DIR/harness/run_multimodal_slices.sh"
else
    echo "$(ts) [REUSE] multimodal-slices-tier2: already certified for $FP"
fi

if needs_stamp "hg005-truth" || needs_stamp "na24385-b37-truth"; then
    ensure_media_stack_minimal
    step_t0=$SECONDS
    echo "$(ts) [RUN] hg005-truth & na24385-b37-truth: Certifying Multi-Modal Truth Concordance..."
    bash "$ROOT_DIR/harness/concordance_multimodal.sh"
    echo "$(ts) [DONE] hg005-truth & na24385-b37-truth ($((SECONDS - step_t0))s)"
else
    echo "$(ts) [REUSE] hg005-truth & na24385-b37-truth: already certified for $FP"
fi

if [[ "$ran_perf_target" -eq 1 ]] || needs_stamp "perf-budget"; then
    ensure_media_stack_minimal
    echo "$(ts) [RUN] perf-budget: Certifying 5-Target Performance Budget..."
    mkdir -p scratch/g4/perf-budget
    python3 harness/perf_budget.py hg008-tier2 seqc2-exome-tier2 hg002-tier2 amplicon-tier2 hg008-cram-twin > scratch/g4/perf-budget/extra.json
    python3 harness/record_evidence.py perf-budget PASS scratch/g4/perf-budget \
      -- python3 harness/perf_budget.py hg008-tier2 seqc2-exome-tier2 hg002-tier2 amplicon-tier2 hg008-cram-twin
else
    echo "$(ts) [REUSE] perf-budget: already certified for $FP"
fi
restore_media_stack_up

if needs_stamp "musl-ci"; then
    echo "$(ts) [RUN] musl-ci: Certifying Static musl Binary & GNU/musl Equivalence..."
    cargo test --target x86_64-unknown-linux-musl
    bash "$ROOT_DIR/harness/bin_equiv.sh"
    python3 harness/record_evidence.py musl-ci PASS - -- bash -c "cargo test --target x86_64-unknown-linux-musl && bash harness/bin_equiv.sh"
else
    echo "$(ts) [REUSE] musl-ci: already certified for $FP"
fi

echo "$(ts) [RUN] Micro vardictcpp third-arm cell (advisory; gate stays java==rust) ---"
KEEP_DIR="$ROOT_DIR/scratch/recertify-micro" MIN_VARIANTS=1 \
  bash "$ROOT_DIR/harness/compare.sh" fixtures/micro/micro.ref.fa \
  fixtures/micro/micro.bam fixtures/micro/micro.bed

echo "$(ts) --- Golden store: pinned-baseline reuse in this run ---"
bash "$ROOT_DIR/harness/golden_store.sh" stats --run "$GOLDEN_RUN_ID" ${GOLDEN_MIN_HIT:+--min-hit "$GOLDEN_MIN_HIT"}
# Unset GOLDEN_RUN_ID before acceptance.sh so item 3 stamps each suite's own 33-cell ledger
unset GOLDEN_RUN_ID

echo "$(ts) [Recertify 4/5] Synchronizing documentation fingerprint & SHA-256 manifest tables..."
python3 "$ROOT_DIR/harness/sync_evidence_docs.py" --repo-root "$ROOT_DIR"

echo "$(ts) Checking 4-quadrant clinical confusion-matrix ratchets (RWD evidence + monotonicity)..."
python3 "$ROOT_DIR/harness/confusion_ratchet.py" --check-rwd --from-evidence --require-group evidence
if git rev-parse --verify origin/main >/dev/null 2>&1; then
    python3 "$ROOT_DIR/harness/confusion_ratchet.py" --verify-git-monotonic origin/main
fi

echo "$(ts) [Recertify 5/5] Running Master Acceptance Gate (8/8)..."
bash "$ROOT_DIR/harness/acceptance.sh"

echo "================================================================================"
echo " $(ts) RELEASE RECERTIFICATION COMPLETE ($((SECONDS - RECERT_T0))s): All gates PASS under fingerprint $FP"
echo "================================================================================"
