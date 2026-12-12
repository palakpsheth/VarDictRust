#!/usr/bin/env bash
set -euo pipefail
# Provision the VarDictJava 1.8.3 reference oracle from its pinned environment file.
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_YML="$ROOT_DIR/benchmarks/env/vardict-oracle.yml"
solver_arg=""
if conda create --help 2>&1 | awk '/--solver/ { found=1 } END { exit !found }'; then
  solver_arg="--solver=libmamba"
fi
# True iff every package pinned in the yml is installed at that exact version (and build, when pinned).
env_matches_yml() {
  conda list -n vardict-oracle 2>/dev/null | awk -v yml="$ENV_YML" '
    NF >= 3 && $1 != "#" { ver[$1] = $2; build[$1] = $3 }
    END {
      while ((getline line < yml) > 0) {
        if (line !~ /^  - /) continue
        n = split(substr(line, 5), pin, "=")
        if (n < 2) continue
        if (ver[pin[1]] != pin[2]) exit 1
        if (n >= 3 && build[pin[1]] != pin[3]) exit 1
      }
      exit 0
    }'
}
if ! conda env list | awk '$1 == "vardict-oracle" { found=1 } END { exit !found }'; then
  conda env create -y -f "$ENV_YML" $solver_arg
elif ! env_matches_yml; then
  conda env update -n vardict-oracle -f "$ENV_YML" --prune $solver_arg
fi
echo "oracle ready: conda run -n vardict-oracle vardict-java --version"
