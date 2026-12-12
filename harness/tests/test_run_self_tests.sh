#!/usr/bin/env bash
# Self-test for harness/run_self_tests.sh: a zero-test discovery must fail closed,
# while a non-empty passing suite stays green.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir -p "$T/bin"
printf '#!/usr/bin/env bash\nexit 0\n' > "$T/bin/bcftools"
chmod +x "$T/bin/bcftools"

mk_tree() { # <dir>: runner + portable lib with an empty tests dir
  mkdir -p "$1/harness/lib" "$1/harness/tests"
  cp "$ROOT/harness/run_self_tests.sh" "$1/harness/"
  cp "$ROOT/harness/lib/portable.sh" "$1/harness/lib/"
}

# 1. Zero discovered tests must be a failure, never a green "ALL 0 ... PASSED".
mk_tree "$T/empty"
out=$(PATH="$T/bin:$PATH" bash "$T/empty/harness/run_self_tests.sh" 2>&1) && rc=0 || rc=$?
[ "$rc" -ne 0 ] || { echo "FAIL: run_self_tests.sh exited 0 with zero discovered tests"; exit 1; }
grep -qiE 'no .*tests? discovered|zero tests' <<<"$out" \
  || { echo "FAIL: zero-test failure did not explain itself: $out"; exit 1; }

# 2. Positive control: one passing test is still green.
mk_tree "$T/one"
printf '#!/usr/bin/env bash\nexit 0\n' > "$T/one/harness/tests/test_ok.sh"
PATH="$T/bin:$PATH" bash "$T/one/harness/run_self_tests.sh" >/dev/null 2>&1 \
  || { echo "FAIL: run_self_tests.sh rejected a one-test passing suite"; exit 1; }

echo "PASS test_run_self_tests"
