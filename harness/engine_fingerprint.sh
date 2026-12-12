#!/usr/bin/env bash
# Content hash of everything that can change engine output or the Tier-2 gate.
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/lib/portable.sh"
GATE_FILES=(
  Cargo.toml
  Cargo.lock
  crates/vardictrust-core/Cargo.toml
  crates/vardictrust/Cargo.toml
  crates/vardictrust-core/src
  crates/vardictrust/src
  harness/lib/portable.sh
  harness/compare.sh
  harness/run_oracle.sh
  harness/run_cpp.sh
  harness/cram_twin.sh
  harness/staple_cpp_extra.sh
  harness/golden_store.sh
  harness/golden_store.py
  benchmarks/env/vardict-oracle.yml
  harness/setup_oracle.sh
  harness/compare_vcf.py
  harness/concordance.sh
  harness/concordance_germline.sh
  harness/concordance_multimodal.sh
  harness/concordance_pair.sh
  harness/concordance_sv.sh
  harness/lib/concordance_cpp.sh
  harness/record_evidence.py
  harness/perf_budget.py
  harness/run_extended_coverage.sh
  harness/run_multimodal_slices.sh
  harness/slices.tsv
  fixtures/micro
  VarDictJava
)

# --perf: only what can change speed or RSS (engine sources, manifests, lockfile) — the scale-bench carry key.
if [ "${1:-}" = "--perf" ]; then
  GATE_FILES=(Cargo.toml Cargo.lock crates/vardictrust-core/Cargo.toml crates/vardictrust/Cargo.toml crates/vardictrust-core/src crates/vardictrust/src)
fi

git diff --quiet HEAD -- "${GATE_FILES[@]}" \
  || { echo "engine_fingerprint: uncommitted changes under engine sources, manifests, comparators, runners, fixtures, or oracle" >&2; exit 1; }

{
  for f in "${GATE_FILES[@]}"; do
    git rev-parse "HEAD:$f"
  done
  cargo metadata --locked --format-version 1 | python3 -c 'import json,sys
m=json.load(sys.stdin); print("\n".join(sorted(p["name"]+"@"+p["version"] for p in m["packages"] if p.get("source"))))'
} | portable_sha256 | cut -c1-16

