#!/usr/bin/env bash
# harness/pr_check.sh — Standard PR Regression & Performance Gate
# Enforces full regression testing, code hygiene, and performance metric checks on all PRs.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT_DIR/harness/lib/portable.sh"
DATA_ROOT="$(resolve_data_root "$ROOT_DIR")"

SLICE_KEEP_TMP=$(mktemp -d)
PR_INTEGRATION_LOG="$SLICE_KEEP_TMP/pr_integration.log"
trap 'rm -rf "$SLICE_KEEP_TMP"' EXIT
export SLICE_KEEP="${SLICE_KEEP:-$SLICE_KEEP_TMP}"
export VARDICT_BIN="${VARDICT_BIN:-$ROOT_DIR/target/release/vardictrust}"
export COMPARE_NO_TIME=1
export RUST_TEST_THREADS="${RUST_TEST_THREADS:-4}"
export RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-4}"
export RUST_THREADS="${RUST_THREADS:-1}"
ts() { date '+[%H:%M:%S]'; }
PR_T0=$SECONDS

echo "=== $(ts) VarDictRust PR Regression & Performance Gate ==="

# Pre-flight: Git-2.34-compatible 3-way mergeability guard against origin/main
git fetch origin main --quiet 2>/dev/null || true
if git rev-parse --verify origin/main >/dev/null 2>&1; then
  if ! git merge-base --is-ancestor origin/main HEAD 2>/dev/null; then
    base="$(git merge-base origin/main HEAD 2>/dev/null || true)"
    if [[ -n "$base" ]] && git merge-tree "$base" origin/main HEAD | awk '/^\+<<<<<<< \.our$/ { found=1 } END { exit !found }'; then
      echo "ERROR: Branch has merge conflicts with 'origin/main' (causes GitHub Actions pull_request workflows to be skipped)." >&2
      echo "Run: git fetch origin main && git rebase origin/main" >&2
      exit 1
    fi
  fi
fi

# Stage 1: Hygiene (fmt, lint_ratchet, 3-mode clippy, fuzz compile, unit + integration + robustness tests, release binary)
st_t0=$SECONDS
echo "$(ts) [Stage 1/6] Running workspace hygiene and unit tests..."
cargo fmt --all -- --check
bash harness/lint_ratchet.sh --scan-only
cargo clippy --workspace --all-targets --no-default-features -- -D warnings
cargo clippy --workspace --all-targets -- -D warnings
cargo clippy --all-targets --all-features -- -D warnings
cargo check --manifest-path crates/vardictrust-core/fuzz/Cargo.toml --bins --target-dir target/fuzz-check
cargo test --workspace --bins --lib --tests
cargo build -q --release
echo "$(ts) [Stage 1/6] PASS ($((SECONDS - st_t0))s)"

# Stage 2: Crash robustness test suite (executed in Stage 1 workspace test pass)
echo "$(ts) [Stage 2/6] Crash robustness test suite verified in workspace test pass (0s)."

# Stage 3: Tier-1 Upstream Integration Corpus (92 fixtures: 91 PASS / 1 XFAIL)
st_t0=$SECONDS
echo "$(ts) [Stage 3/6] Running Tier-1 integration regression corpus..."
status=0
exec 3>&1
INTEGRATION_PROGRESS_FD=3 bash harness/run_integration.sh > "$PR_INTEGRATION_LOG" 2>&1 || status=$?
exec 3>&-
[ "$status" -eq 0 ] \
  && grep -qx 'PASS: 91  XFAIL: 1  FAIL: 0  SKIP: 0  XPASS: 0' "$PR_INTEGRATION_LOG" \
  && [ "$(grep -c '^XFAIL: ' "$PR_INTEGRATION_LOG")" -eq 1 ] \
  && grep -qxF 'XFAIL: Simple;hard_clip_case.fa;hard_clip_next_to_del_test2.bam;test;6434-6564;-f 0.0 -p -r 1.txt (UB-4 upstream fixture defect, verified against live-oracle signature)' "$PR_INTEGRATION_LOG" \
  || {
    echo "PR Regression Failure: Tier-1 corpus did not match expected 91 PASS / 1 XFAIL signature (exit status: $status)!"
    cat "$PR_INTEGRATION_LOG"
    exit 1
  }
echo "$(ts) [Stage 3/6] Tier-1 integration corpus PASS: 91 PASS / 1 XFAIL ($((SECONDS - st_t0))s)"

# Stage 4: Tier-2 Dual-Engine Differential Parity (Pinned Oracle vs Rust)
st_t0=$SECONDS
echo "$(ts) [Stage 4/6] Running Tier-2 differential parity suites against oracle..."
SLICE_IDS=(micro s1a s1b tiny s3 s4 s5 s6 s7 s8 s9)
(
  {
    s_t0=$(now_ms)
    ( set +e; KEEP_DIR="$SLICE_KEEP_TMP/micro" RUST_THREADS=1 MIN_VARIANTS=1 bash harness/compare.sh fixtures/micro/micro.ref.fa fixtures/micro/micro.bam fixtures/micro/micro.bed > "$SLICE_KEEP_TMP/micro.log" 2>&1 ); rc=$?
    printf '%d\n' "$(( $(now_ms) - s_t0 ))" > "$SLICE_KEEP_TMP/micro.ms"
    printf '%d\n' "$rc" > "$SLICE_KEEP_TMP/micro.rc.tmp" && mv "$SLICE_KEEP_TMP/micro.rc.tmp" "$SLICE_KEEP_TMP/micro.rc"
  } &
  for id in s1a s1b tiny s3 s4 s5 s6 s7 s8 s9; do
    while [ "$(jobs -rp | wc -l)" -ge "${JOBS:-8}" ]; do
      wait -n 2>/dev/null || sleep 0.02
    done
    {
      s_t0=$(now_ms)
      ( set +e; RUST_THREADS=1 bash harness/run_slice.sh "$id" > "$SLICE_KEEP_TMP/$id.log" 2>&1 ); rc=$?
      printf '%d\n' "$(( $(now_ms) - s_t0 ))" > "$SLICE_KEEP_TMP/$id.ms"
      printf '%d\n' "$rc" > "$SLICE_KEEP_TMP/$id.rc.tmp" && mv "$SLICE_KEEP_TMP/$id.rc.tmp" "$SLICE_KEEP_TMP/$id.rc"
    } &
  done
  wait
) &
POOL_PID=$!

for idx in "${!SLICE_IDS[@]}"; do
  id="${SLICE_IDS[$idx]}"
  k=$((idx + 1))
  while [ ! -f "$SLICE_KEEP_TMP/$id.rc" ] && kill -0 "$POOL_PID" 2>/dev/null; do
    sleep 0.02
  done
  if [ "$(cat "$SLICE_KEEP_TMP/$id.rc" 2>/dev/null || echo 1)" -ne 0 ]; then
    echo "FAIL slice $id:"
    cat "$SLICE_KEEP_TMP/$id.log"
    wait "$POOL_PID" 2>/dev/null || true
    exit 1
  fi
  s_vars=$(grep -vc '^#' "$SLICE_KEEP_TMP/$id/rust.vcf" 2>/dev/null || echo 0)
  s_ms=$(cat "$SLICE_KEEP_TMP/$id.ms" 2>/dev/null || echo 0)
  echo "$(ts) [slice $k/${#SLICE_IDS[@]}] $id: MATCH ($s_vars variants, ${s_ms}ms)"
done
wait "$POOL_PID" 2>/dev/null || true
echo "$(ts) All 10 Tier-2 standard slices (s1a..s9) + micro passed."

echo "$(ts) Running 17-modality extended coverage suite (--no-record)..."
bash harness/run_extended_coverage.sh --no-record

echo "$(ts) Running portable CI invariants gate..."
bash harness/run_portable_invariants.sh

if git rev-parse --verify origin/main >/dev/null 2>&1; then
  echo "$(ts) Verifying 4-quadrant clinical confusion-matrix ratchet monotonicity against origin/main..."
  python3 harness/confusion_ratchet.py --verify-git-monotonic origin/main
fi

if [ ! -d "$DATA_ROOT/scratch/g4/multimodal" ]; then
  echo "ERROR: Multimodal data directory $DATA_ROOT/scratch/g4/multimodal is missing; cannot complete Stage 4 PR gate." >&2
  exit 1
fi
echo "$(ts) Running 18-slice multimodal suite (--no-record)..."
bash harness/run_multimodal_slices.sh --no-record
echo "$(ts) [Stage 4/6] PASS ($((SECONDS - st_t0))s)"

# Stage 5: Performance & Memory Benchmark Regression Check
st_t0=$SECONDS
echo "$(ts) [Stage 5/6] Checking performance budgets on benchmark targets..."
if [ -f benchmarks/evidence/perf-budget.json ]; then
  python3 harness/perf_budget.py hg008-tier2 seqc2-exome-tier2 hg002-tier2 amplicon-tier2 hg008-cram-twin
fi
echo "$(ts) [Stage 5/6] PASS ($((SECONDS - st_t0))s)"

# Stage 6: Security & Supply-Chain Hygiene (Gitleaks, cargo-deny, cargo-audit)
st_t0=$SECONDS
echo "$(ts) [Stage 6/6] Scanning commits for secrets and auditing supply chain..."
GITLEAKS_BIN="$(find_gitleaks || true)"
if [ -n "$GITLEAKS_BIN" ]; then
  "$GITLEAKS_BIN" detect --source . -v
else
  echo "ERROR: gitleaks scanner not found. Install gitleaks to satisfy PR security gate." >&2
  exit 1
fi
if command -v cargo-deny >/dev/null 2>&1; then
  cargo deny --all-features check advisories licenses bans sources
else
  echo "ERROR: cargo-deny not found. Install via 'cargo install --locked cargo-deny' to satisfy PR supply-chain gate." >&2
  exit 1
fi
if command -v cargo-audit >/dev/null 2>&1; then
  cargo audit
else
  echo "ERROR: cargo-audit not found. Install via 'cargo install --locked cargo-audit' to satisfy PR vulnerability gate." >&2
  exit 1
fi
echo "$(ts) [Stage 6/6] PASS ($((SECONDS - st_t0))s)"

echo "=== $(ts) ALL PR REGRESSION & PERFORMANCE GATES PASSED ($((SECONDS - PR_T0))s) ==="
