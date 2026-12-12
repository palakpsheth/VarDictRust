#!/usr/bin/env bash
set -euo pipefail
# Provision the VarDictJava 1.8.3 reference oracle from its pinned environment file.
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_YML="$ROOT_DIR/benchmarks/env/vardict-oracle.yml"
solver_arg=""
if conda create --help 2>&1 | awk '/--solver/ { found=1 } END { exit !found }'; then
  solver_arg="--solver=libmamba"
fi
if ! conda env list | awk '/vardict-oracle/ { found=1 } END { exit !found }'; then
  conda env create -y -f "$ENV_YML" $solver_arg
elif ! conda run -n vardict-oracle Rscript --version 2>&1 | awk '/4\.6\./ { found=1 } END { exit !found }'; then
  conda env update -y -n vardict-oracle -f "$ENV_YML" --prune $solver_arg
fi
echo "oracle ready: conda run -n vardict-oracle vardict-java --version"
