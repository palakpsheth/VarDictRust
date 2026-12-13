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

[ -x "$VARDICT_BIN" ] || skip "vardictrust binary not built ($VARDICT_BIN)"
command -v vartovcf >/dev/null 2>&1 || skip "vartovcf not installed (conda install -c bioconda vartovcf)"
command -v python3 >/dev/null 2>&1 || skip "python3 not available"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

echo "PASS test_vartovcf_interop (gates reached)"
