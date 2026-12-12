#!/usr/bin/env bash
# =============================================================================
# VarDictRust v1.3.0 — Harness Self-Test Runner (harness/run_self_tests.sh)
# Automated Tier 6 Harness Diagnostic Runner for VarDictRust v1.3.0.
#
# Discovers and executes all 39 harness diagnostic scripts (25 shell tests
# and 14 python test suites in harness/tests/), reporting unified status.
# Exits 0 only if all 39 tests pass; exits 1 on any failure.
#
# Adheres to Host Policy A3:
# - Minimal CPU overhead (< 10 seconds total runtime)
# - No persistent artifact generation
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
TESTS_DIR="$SCRIPT_DIR/tests"
source "$SCRIPT_DIR/lib/portable.sh"
cd "$ROOT_DIR"

COMMON_GIT_DIR="$(git -C "$ROOT_DIR" rev-parse --path-format=absolute --git-common-dir 2>/dev/null || true)"
if [[ -n "$COMMON_GIT_DIR" && -d "$(dirname "$COMMON_GIT_DIR")/VarDictJava" ]]; then
  DATA_ROOT="$(cd "$(dirname "$COMMON_GIT_DIR")" && pwd)"
  mkdir -p "$ROOT_DIR/VarDictJava"
  for sub in testdata src; do
    if [[ ! -e "$ROOT_DIR/VarDictJava/$sub" && -e "$DATA_ROOT/VarDictJava/$sub" ]]; then
      [[ -L "$ROOT_DIR/VarDictJava/$sub" ]] && rm -f "$ROOT_DIR/VarDictJava/$sub"
      ln -s "$DATA_ROOT/VarDictJava/$sub" "$ROOT_DIR/VarDictJava/$sub"
    fi
  done
fi

# Isolate every self-test from the real pinned store: tests rebuild temp fixtures (edge-case BAMs, VCF-header
# cases) whose cells must never be pinned into scratch/golden-store.
export GOLDEN_STORE_DIR="$(mktemp -d)"
trap 'rm -rf "$GOLDEN_STORE_DIR"' EXIT
unset GOLDEN_MODE

if ! command -v bcftools &>/dev/null; then
  export PATH="$G4_TOOLS_BIN:$PATH"
fi

# Discover all diagnostic test files
SH_TESTS=()
while IFS= read -r _t; do
  [ -n "$_t" ] && SH_TESTS+=("$_t")
done < <(find "$TESTS_DIR" -maxdepth 1 -type f -name "test_*.sh" | sort)
PY_TESTS=()
while IFS= read -r _t; do
  [ -n "$_t" ] && PY_TESTS+=("$_t")
done < <(find "$TESTS_DIR" -maxdepth 1 -type f -name "test_*.py" | sort)
TOTAL_TESTS=$(( ${#SH_TESTS[@]} + ${#PY_TESTS[@]} ))
if [ "$TOTAL_TESTS" -eq 0 ]; then
  echo "FAIL: no harness diagnostic tests discovered in $TESTS_DIR" >&2
  exit 1
fi

echo "================================================================================"
echo " VarDictRust v1.3.0 Harness Diagnostic Self-Test Suite"
echo " Discovered $TOTAL_TESTS Diagnostic Tests in $TESTS_DIR"
echo "================================================================================"

PASSED=0
FAILED=0
declare -a FAILURES=()
CURRENT=0

# 1. Run Shell Diagnostic Tests
for t in "${SH_TESTS[@]}"; do
  CURRENT=$((CURRENT + 1))
  name="$(basename "$t")"
  printf "[%2d/%2d] Running %-32s " "$CURRENT" "$TOTAL_TESTS" "$name..."
  start_ms=$(now_ms)

  if out=$(bash "$t" 2>&1); then
    end_ms=$(now_ms)
    elapsed_ms=$(( end_ms - start_ms ))
    echo "PASS (${elapsed_ms}ms)"
    PASSED=$((PASSED + 1))
  else
    echo "FAIL"
    echo "$out" | sed 's/^/    /'
    FAILED=$((FAILED + 1))
    FAILURES+=("$name")
  fi
done

# 2. Run Python Diagnostic Unit Test Suites
for t in "${PY_TESTS[@]}"; do
  CURRENT=$((CURRENT + 1))
  name="$(basename "$t")"
  printf "[%2d/%2d] Running %-32s " "$CURRENT" "$TOTAL_TESTS" "$name..."
  start_ms=$(now_ms)

  if out=$(python3 -m unittest "$t" 2>&1); then
    end_ms=$(now_ms)
    elapsed_ms=$(( end_ms - start_ms ))
    echo "PASS (${elapsed_ms}ms)"
    PASSED=$((PASSED + 1))
  else
    echo "FAIL"
    echo "$out" | sed 's/^/    /'
    FAILED=$((FAILED + 1))
    FAILURES+=("$name")
  fi
done

echo "================================================================================"
if [[ "$FAILED" -eq 0 ]]; then
  echo " ALL $TOTAL_TESTS HARNESS DIAGNOSTIC TESTS PASSED SUCCESSFULLY"
  echo "================================================================================"
  exit 0
else
  echo " FAILED: $FAILED / $TOTAL_TESTS tests failed: ${FAILURES[*]}"
  echo "================================================================================"
  exit 1
fi
