#!/usr/bin/env bash
set -uo pipefail
# Test for harness/run_oracle.sh and harness/compare.sh platform guard (Issue B).
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; fail=0
export GOLDEN_STORE_DIR="$T/store"

mkdir -p "$T/bin"
cat > "$T/bin/uname" <<'EOF'
#!/usr/bin/env bash
case "${1:-}" in
  -s) echo "${FAKE_OS:-Darwin}" ;;
  -m) echo "${FAKE_ARCH:-arm64}" ;;
  *) echo "${FAKE_OS:-Darwin} ${FAKE_ARCH:-arm64}" ;;
esac
EOF
printf '#!/usr/bin/env bash\nprintf "%%s\\n" "$@" > "$STUB_LOG"; shift 3; exec "$@"\n' > "$T/bin/conda"
printf '#!/usr/bin/env bash\necho fake\n' > "$T/bin/vardict-java"
for s in teststrandbias.R var2vcf_valid.pl testsomatic.R var2vcf_paired.pl; do
  printf '#!/usr/bin/env bash\ncat\n' > "$T/bin/$s"
done
cat > "$T/bin/docker" <<'EOF'
#!/usr/bin/env bash
printf "%s\n" "$@" > "$DOCKER_LOG"
seen=":"
prev=""
for a in "$@"; do
  if [ "$prev" = "-v" ]; then
    dst="${a#*:}"
    case "$seen" in
      *":$dst:"*) echo "Duplicate mount point: $dst" >&2; exit 125 ;;
      *) seen="${seen}${dst}:" ;;
    esac
  fi
  prev="$a"
done
exit 0
EOF
chmod +x "$T/bin"/*

export STUB_LOG="$T/args" DOCKER_LOG="$T/docker_args"

# 1. Darwin/arm64 without ORACLE_CONTAINER must fail fast (exit 2) with ORACLE-PLATFORM on stderr.
err1=$( env -u ORACLE_CONTAINER PATH="$T/bin:$PATH" bash harness/run_oracle.sh r.fa b.bam x.bed "$T/o1.vcf" S 2>&1 )
rc1=$?
[ "$rc1" -eq 2 ] || { echo "FAIL1: expected exit 2 on Darwin/arm64, got $rc1"; fail=1; }
grep -q 'ORACLE-PLATFORM: unsupported oracle host Darwin/arm64 (R long double divergence); set ORACLE_CONTAINER=1 to run the linux/amd64 oracle container.' <<<"$err1" \
  || { echo "FAIL1: missing ORACLE-PLATFORM message on stderr: $err1"; fail=1; }

# 2. Linux/aarch64 without ORACLE_CONTAINER must fail fast (exit 2) with ORACLE-PLATFORM on stderr.
err2=$( env -u ORACLE_CONTAINER FAKE_OS=Linux FAKE_ARCH=aarch64 PATH="$T/bin:$PATH" bash harness/run_oracle.sh r.fa b.bam x.bed "$T/o2.vcf" S 2>&1 )
rc2=$?
[ "$rc2" -eq 2 ] || { echo "FAIL2: expected exit 2 on Linux/aarch64, got $rc2"; fail=1; }
grep -q 'ORACLE-PLATFORM: unsupported oracle host Linux/aarch64 (R long double divergence); set ORACLE_CONTAINER=1 to run the linux/amd64 oracle container.' <<<"$err2" \
  || { echo "FAIL2: missing ORACLE-PLATFORM message on stderr: $err2"; fail=1; }

# 3. compare.sh on Darwin/arm64 without ORACLE_CONTAINER must also fail fast (exit 2) with ORACLE-PLATFORM.
err3=$( env -u ORACLE_CONTAINER PATH="$T/bin:$PATH" bash harness/compare.sh r.fa b.bam x.bed S 2>&1 )
rc3=$?
[ "$rc3" -eq 2 ] || { echo "FAIL3: expected compare.sh exit 2 on Darwin/arm64, got $rc3"; fail=1; }
grep -q 'ORACLE-PLATFORM: unsupported oracle host Darwin/arm64 (R long double divergence); set ORACLE_CONTAINER=1 to run the linux/amd64 oracle container.' <<<"$err3" \
  || { echo "FAIL3: compare.sh missing ORACLE-PLATFORM message: $err3"; fail=1; }

# 4. Darwin/arm64 with ORACLE_CONTAINER=1 dispatches via docker --platform linux/amd64.
ORACLE_CONTAINER=1 PATH="$T/bin:$PATH" bash harness/run_oracle.sh r.fa b.bam x.bed "$T/o4.vcf" S -th 4 >/dev/null 2>&1
rc4=$?
[ "$rc4" -eq 0 ] || { echo "FAIL4: expected exit 0 with ORACLE_CONTAINER=1, got $rc4"; fail=1; }
[ "$(grep -A1 -x -- '--platform' "$DOCKER_LOG" | tail -1)" = "linux/amd64" ] \
  || { echo "FAIL4: docker not invoked with --platform linux/amd64"; fail=1; }

# 5. Linux/x86_64 succeeds directly without ORACLE-PLATFORM error.
err5=$( env -u ORACLE_CONTAINER FAKE_OS=Linux FAKE_ARCH=x86_64 PATH="$T/bin:$PATH" bash harness/run_oracle.sh r.fa b.bam x.bed "$T/o5.vcf" S -th 4 2>&1 )
rc5=$?
[ "$rc5" -eq 0 ] || { echo "FAIL5: expected exit 0 on Linux/x86_64, got $rc5 ($err5)"; fail=1; }
! grep -q 'ORACLE-PLATFORM' <<<"$err5" || { echo "FAIL5: unexpected ORACLE-PLATFORM on Linux/x86_64"; fail=1; }

# 6. setup_oracle.sh provisions from benchmarks/env/vardict-oracle.yml (pinned), not an inline package list.
mkdir -p "$T/condabin"
cat > "$T/condabin/conda" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$CONDA_LOG"
if [ "$1 $2" = "env list" ]; then
  if [ "${CONDA_ENV_DECOY:-0}" = "1" ]; then
    echo "my-vardict-oracle2   /tmp/envs/my-vardict-oracle2"
  elif [ "${CONDA_ENV_EXISTS:-0}" = "1" ]; then
    echo "vardict-oracle   /tmp/envs/vardict-oracle"
  fi
elif [ "$1 $2" = "list -n" ] && [ -n "${CONDA_LIST_FIXTURE:-}" ]; then
  cat "$CONDA_LIST_FIXTURE"
elif [ "$1 $2" = "run -n" ]; then
  echo "R version ${CONDA_R_VERSION:-4.5.0} (fake)"
elif [ "$1 $2" = "env update" ]; then
  for a in "$@"; do
    if [ "$a" = "-y" ]; then echo "conda: error: unrecognized arguments: -y" >&2; exit 2; fi
  done
fi
exit 0
EOF
chmod +x "$T/condabin/conda"
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
YML="$ROOT_DIR/benchmarks/env/vardict-oracle.yml"
# `conda list` fixture: every yml pin as an installed package, optionally overriding one package.
installed_fixture() {
  awk -v override="${1:-}" -v override_pkg="${2:-}" '/^  - / {
    split(substr($0, 5), p, "=")
    if (override != "" && p[1] == override_pkg) p[2] = override
    printf "%s %s %s\n", p[1], p[2], (p[3] == "" ? "build_0" : p[3])
  }' "$YML"
}
CONDA_LOG="$T/conda.log" PATH="$T/condabin:$PATH" bash "$ROOT_DIR/harness/setup_oracle.sh" >/dev/null 2>&1
grep -q "env create .*-f $YML" "$T/conda.log" \
  || { echo "FAIL6: setup_oracle.sh did not create the oracle env from the pinned yml: $(cat "$T/conda.log" 2>/dev/null)"; fail=1; }
grep -q 'vardict-java=' "$T/conda.log" \
  && { echo "FAIL6: setup_oracle.sh passed an inline unpinned package list"; fail=1; }
# 6b. Existing env whose pins do not match the yml must be synced from it (no `-y`: `conda env update` rejects it).
: > "$T/conda.log"
if ! CONDA_ENV_EXISTS=1 CONDA_LOG="$T/conda.log" PATH="$T/condabin:$PATH" bash "$ROOT_DIR/harness/setup_oracle.sh" >/dev/null 2>&1; then
  echo "FAIL6b: setup_oracle.sh update branch failed: $(cat "$T/conda.log" 2>/dev/null)"; fail=1
fi
grep -q "env update .*-f $YML" "$T/conda.log" \
  || { echo "FAIL6b: setup_oracle.sh did not update the oracle env from the pinned yml: $(cat "$T/conda.log" 2>/dev/null)"; fail=1; }
# 6c. R 4.6 alone must not suppress the sync: a stale vardict-java still triggers the update.
: > "$T/conda.log"
installed_fixture 1.8.2 vardict-java > "$T/conda-list.txt"
if ! CONDA_ENV_EXISTS=1 CONDA_R_VERSION=4.6.0 CONDA_LIST_FIXTURE="$T/conda-list.txt" CONDA_LOG="$T/conda.log" PATH="$T/condabin:$PATH" bash "$ROOT_DIR/harness/setup_oracle.sh" >/dev/null 2>&1; then
  echo "FAIL6c: setup_oracle.sh update branch failed: $(cat "$T/conda.log" 2>/dev/null)"; fail=1
fi
grep -q "env update .*-f $YML" "$T/conda.log" \
  || { echo "FAIL6c: R 4.6 suppressed the update of a stale vardict-java env: $(cat "$T/conda.log" 2>/dev/null)"; fail=1; }
# 6d. Every yml pin installed: no update (no needless prune churn).
: > "$T/conda.log"
installed_fixture > "$T/conda-list.txt"
CONDA_ENV_EXISTS=1 CONDA_R_VERSION=4.6.0 CONDA_LIST_FIXTURE="$T/conda-list.txt" CONDA_LOG="$T/conda.log" PATH="$T/condabin:$PATH" bash "$ROOT_DIR/harness/setup_oracle.sh" >/dev/null 2>&1
grep -q "env update" "$T/conda.log" \
  && { echo "FAIL6d: setup_oracle.sh updated an env that already matches every yml pin"; fail=1; }

# 6e. A lookalike env name (my-vardict-oracle2) must not satisfy the exact-name check.
: > "$T/conda.log"
CONDA_ENV_DECOY=1 CONDA_LOG="$T/conda.log" PATH="$T/condabin:$PATH" bash "$ROOT_DIR/harness/setup_oracle.sh" >/dev/null 2>&1
grep -q "env create .*-f $YML" "$T/conda.log" \
  || { echo "FAIL6e: lookalike env my-vardict-oracle2 suppressed the create of vardict-oracle: $(cat "$T/conda.log" 2>/dev/null)"; fail=1; }

[ "$fail" -eq 0 ] && echo "PASS test_oracle_platform"
exit "$fail"
