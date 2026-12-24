#!/usr/bin/env bash
# VarDictRust Pre-v2.0.0 Clinical Validation Study Orchestrator
# - Strict allowlist / regex CLI parser (zero dynamic code execution)
# - Quoted bash arrays only for all subprocess invocations
# - Top-level exclusive flock on $CACHE_DIR/study_compute.lock (skipped under --dry-run/--dry-run-only)
# - Passes --lock-held to child Python workers to prevent self-deadlock
# - Schedules Stage-1 Gate G (Issue #185) strictly before P1 -> P2 -> P3 -> pilot-audit
# - Enforces --gcp-burst={off,soc,pods} budget cap <= $50 USD, --oci-burst={off,phase1,rerun,drain,teardown-paid,smoke-live} budget cap <= $270 USD (mutually exclusive), and owner approval on stage-curated-spec

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

DEFAULT_CACHE_DIR="/mnt/media_backups/vardictrust-clinical-v2-study-cache"
DEFAULT_VARDICTRUST_BIN="/mnt/media_backups/VarDictRust/target/release/vardictrust"
MANIFEST_PATH="${SCRIPT_DIR}/config/plane0_pods_manifest.json"
CONVEYOR_PY="${SCRIPT_DIR}/scripts/plane0_conveyor.py"

BOOTSTRAP=0
STAGE=""
SINGLE_POD=""
PODS_RAW=""
declare -a POD_LIST=()
WORKERS="2"
SCOPE="all"
CACHE_DIR="${DEFAULT_CACHE_DIR}"
RESULTS_DIR=""
RESULTS_DIR_EXPLICIT=0
ENGINE_TAG=""
ARMS_RAW=""
BASELINE_RESULTS_DIR=""
DRIVE_ARCHIVE="auto"
RCLONE_REMOTE="vardictrust_gdrive"
VARDICTRUST_BIN_OVERRIDE=""
VARDICTRUST_BIN_EXPLICIT=0
GCP_BURST="off"
GCP_BUDGET_USD=""
OCI_BURST="off"
OCI_BUDGET_USD=""
CONFIRM_OWNER_APPROVED=0
VERIFY_ONLY=0
DRY_RUN=0
STUDY_LOCK_FD=""

usage() {
  cat <<'EOF'
Usage: reproduce_study.sh [OPTIONS]

Options:
  --bootstrap                     Initialize zero-spill sandbox dirs and engine capability inventory.
  --stage <stage>                 Run study stage. Allowed values (14 stages):
                                    plane0-prebake, pilot-pods, remaining-pods, precompute-shards,
                                    materialize-pod, compute-pod, harvest-goldens, evict-pod,
                                    pilot-audit, aggregate, rca, stage-curated-spec, slides,
                                    drive-sync
  --pod <pod>                     Single pod ID (P0..P10b).
  --pods <p1,p2,...>              Comma-separated list of pod IDs (e.g. P1,P2,P3).
  --workers <N>                   Worker concurrency (integer 1..64, default: 2).
  --scope <scope>                 Claim scope (all|pilot|full|primary|companion|claims|p1-p3|remaining
                                  or comma-separated C01..C18 / HPC).
  --cache-dir <path>              Study cache directory strictly under /mnt/media_backups/.
  --results-dir <path>            Study results directory strictly under /mnt/media_backups/.
  --engine-tag <tag>              Versioned candidate run tag isolating outputs under
                                  $CACHE_DIR/runs/<tag>/{calls,stats,results,checkpoint_ledger.jsonl}.
  --arms <a1,a2,...>              Comma-separated arm allowlist (e.g. Arm_B1,Arm_B2,Arm_B2_cal).
  --baseline-results-dir <path>   Frozen baseline results dir under /mnt/media_backups/ to seed Arm_A/Arm_SoC.
  --drive-archive=<auto|on|off|restore-only>
                                  Google Drive rclone archive mode (default: auto).
  --rclone-remote <name>          rclone remote name (default: vardictrust_gdrive).
  --vardictrust-bin <path>        Explicit absolute path to candidate vardictrust binary.
  --gcp-burst=<off|soc|pods>      GCP burst mode (default: off). Non-off requires --confirm-gcp-budget-usd <= 50.
  --confirm-gcp-budget-usd <usd>  Explicit GCP budget cap matching ^[0-9]+(\.[0-9]{1,2})?$ and <= 50.
  --oci-burst=<off|phase1|rerun|drain|teardown-paid|smoke-live>
                                  OCI burst mode (default: off). phase1/rerun/smoke-live require --confirm-oci-budget-usd <= 270.00;
                                  rerun also requires --engine-tag; mutually exclusive with non-off --gcp-burst.
  --confirm-oci-budget-usd <usd>  Explicit OCI budget cap matching ^[0-9]+(\.[0-9]{1,2})?$ and <= 270.00.
  --confirm-owner-approved        Explicit owner approval for gated stages (e.g. stage-curated-spec).
  --verify | --verify-only        Run read-only manifest and study configuration verification.
  --dry-run | --dry-run-only      Print execution plan without locking or mutating state.
  -h | --help                     Show this help message.
EOF
}

die_usage() {
  printf 'ERROR: %s\n' "$1" >&2
  exit 2
}

validate_stage() {
  local val="$1"
  case "${val}" in
    plane0-prebake|pilot-pods|remaining-pods|precompute-shards|materialize-pod|compute-pod|harvest-goldens|evict-pod|pilot-audit|aggregate|rca|stage-curated-spec|slides|drive-sync)
      return 0
      ;;
    *)
      die_usage "Invalid --stage '${val}'; must be one of the 14 allowlisted stages"
      ;;
  esac
}

validate_single_pod() {
  local pod="$1"
  if [[ ! "${pod}" =~ ^(P0|P1|P2|P3|P4|P4a|P4b|P5|P5a|P5b|P6|P6a|P6b|P7|P8|P8a|P8b|P8c|P9|P10|P10a|P10b)$ ]]; then
    die_usage "Invalid pod identifier '${pod}'"
  fi
}

parse_pods_csv() {
  local raw="$1"
  if [[ -z "${raw}" || "${raw}" == ,* || "${raw}" == *, || "${raw}" == *",,"* ]]; then
    die_usage "Invalid --pods list '${raw}'"
  fi
  local -a parsed=()
  IFS=',' read -r -a parsed <<< "${raw}"
  if [[ "${#parsed[@]}" -eq 0 ]]; then
    die_usage "Empty --pods list"
  fi
  local p
  for p in "${parsed[@]}"; do
    validate_single_pod "${p}"
  done
  POD_LIST=("${parsed[@]}")
}

validate_workers() {
  local val="$1"
  if [[ ! "${val}" =~ ^[1-9][0-9]*$ ]]; then
    die_usage "Invalid --workers '${val}'; expected positive integer 1..64"
  fi
  if (( 10#${val} < 1 || 10#${val} > 64 )); then
    die_usage "Invalid --workers '${val}'; must be between 1 and 64"
  fi
}

validate_scope() {
  local val="$1"
  if [[ "${val}" =~ ^(all|pilot|full|primary|companion|claims|p1-p3|remaining)$ ]]; then
    return 0
  fi
  if [[ "${val}" =~ ^(C(0[1-9]|1[0-8])|HPC(-[1-9][a-c]?)?)(,(C(0[1-9]|1[0-8])|HPC(-[1-9][a-c]?)?))*$ ]]; then
    return 0
  fi
  die_usage "Invalid --scope '${val}'; expected allowlisted scope keyword or comma-separated C01..C18/HPC IDs"
}

validate_media_backups_dir() {
  local label="$1"
  local val="$2"
  if [[ -z "${val}" ]]; then
    die_usage "${label} must not be empty"
  fi
  if [[ ! "${val}" =~ ^/mnt/media_backups/[A-Za-z0-9._/+:@=-]+$ ]]; then
    die_usage "${label} must be a safe path strictly under /mnt/media_backups/, got '${val}'"
  fi
  if [[ "/${val}/" == *"/../"* || "${val}" == *"/.." ]]; then
    die_usage "${label} must not contain '..' traversal segments: '${val}'"
  fi
  local canonical
  canonical="$(realpath -m -- "${val}")"
  if [[ "${canonical}" != /mnt/media_backups/* ]]; then
    die_usage "${label} resolved outside /mnt/media_backups/: '${canonical}'"
  fi
}

validate_gcp_burst_mode() {
  local val="$1"
  case "${val}" in
    off|soc|pods)
      return 0
      ;;
    *)
      die_usage "Invalid --gcp-burst '${val}'; expected one of off, soc, pods"
      ;;
  esac
}

validate_gcp_budget_usd() {
  local raw="$1"
  if [[ ! "${raw}" =~ ^[0-9]+(\.[0-9]{1,2})?$ ]]; then
    die_usage "Invalid --confirm-gcp-budget-usd '${raw}'; must match ^[0-9]+(\\.[0-9]{1,2})?\$ and be <= 50"
  fi
  local whole="${raw%%.*}"
  local frac=""
  if [[ "${raw}" == *.* ]]; then
    frac="${raw#*.}"
  fi
  if (( ${#whole} > 6 )); then
    die_usage "Invalid --confirm-gcp-budget-usd '${raw}'; budget exceeds 50 USD ceiling"
  fi
  while (( ${#frac} < 2 )); do
    frac="${frac}0"
  done
  local cents=$(( 10#${whole} * 100 + 10#${frac} ))
  if (( cents <= 0 || cents > 5000 )); then
    die_usage "Invalid --confirm-gcp-budget-usd '${raw}'; budget must be > 0 and <= 50 USD"
  fi
}

validate_oci_burst_mode() {
  local val="$1"
  case "${val}" in
    off|phase1|rerun|drain|teardown-paid|smoke-live)
      return 0
      ;;
    *)
      die_usage "Invalid --oci-burst '${val}'; expected one of off, phase1, rerun, drain, teardown-paid, smoke-live"
      ;;
  esac
}

validate_oci_budget_usd() {
  local raw="$1"
  if [[ ! "${raw}" =~ ^[0-9]+(\.[0-9]{1,2})?$ ]]; then
    die_usage "Invalid --confirm-oci-budget-usd '${raw}'; must match ^[0-9]+(\\.[0-9]{1,2})?\$ and be <= 270.00"
  fi
  local whole="${raw%%.*}"
  local frac=""
  if [[ "${raw}" == *.* ]]; then
    frac="${raw#*.}"
  fi
  if (( ${#whole} > 6 )); then
    die_usage "Invalid --confirm-oci-budget-usd '${raw}'; budget exceeds 270.00 USD ceiling"
  fi
  while (( ${#frac} < 2 )); do
    frac="${frac}0"
  done
  local cents=$(( 10#${whole} * 100 + 10#${frac} ))
  if (( cents <= 0 || cents > 27000 )); then
    die_usage "Invalid --confirm-oci-budget-usd '${raw}'; budget must be > 0 and <= 270.00 USD"
  fi
}

validate_engine_tag() {
  local val="$1"
  if [[ ! "${val}" =~ ^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$ || "${val}" == *".."* ]]; then
    die_usage "Invalid --engine-tag '${val}'; expected safe tag matching ^[A-Za-z0-9][A-Za-z0-9._-]{0,127}\$ without '..'"
  fi
}

validate_arms_csv() {
  local raw="$1"
  if [[ -z "${raw}" || "${raw}" == ,* || "${raw}" == *, || "${raw}" == *",,"* ]]; then
    die_usage "Invalid --arms list '${raw}'"
  fi
  local -a parsed=()
  IFS=',' read -r -a parsed <<< "${raw}"
  if [[ "${#parsed[@]}" -eq 0 ]]; then
    die_usage "Empty --arms list"
  fi
  local arm
  for arm in "${parsed[@]}"; do
    if [[ ! "${arm}" =~ ^(Arm_A|Arm_B1|Arm_B1_gateG|Arm_B2|Arm_B2_cal|Arm_SoC|Arm_SoC_[A-Za-z0-9_-]+|SubArms|SubArm_[A-Za-z0-9_-]+|UC|UC-([1-9]|1[0-4])_[A-Za-z0-9_-]+)$ ]]; then
      die_usage "Invalid arm token '${arm}' in --arms '${raw}'"
    fi
  done
}

validate_drive_archive_mode() {
  local val="$1"
  case "${val}" in
    auto|on|off|restore-only)
      return 0
      ;;
    *)
      die_usage "Invalid --drive-archive '${val}'; expected one of auto, on, off, restore-only"
      ;;
  esac
}

validate_rclone_remote() {
  local val="$1"
  if [[ ! "${val}" =~ ^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$ ]]; then
    die_usage "Invalid --rclone-remote '${val}'; expected safe remote name matching ^[A-Za-z0-9][A-Za-z0-9_-]{0,63}\$"
  fi
}

validate_vardictrust_bin() {
  local val="$1"
  if [[ -z "${val}" || ! "${val}" =~ ^/[A-Za-z0-9._/+:@=-]+$ ]]; then
    die_usage "Invalid --vardictrust-bin '${val}'; expected safe absolute path"
  fi
  if [[ "/${val}/" == *"/../"* || "${val}" == *"/.." ]]; then
    die_usage "Invalid --vardictrust-bin '${val}'; must not contain '..' traversal segments"
  fi
}

# ---------------------------------------------------------------------------
# Strict CLI argument parser (allowlist + regex, zero dynamic code execution)
# ---------------------------------------------------------------------------
while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help)
      usage
      exit 0
      ;;
    --bootstrap)
      BOOTSTRAP=1
      shift
      ;;
    --stage)
      [[ $# -ge 2 ]] || die_usage "--stage requires a value"
      validate_stage "$2"
      STAGE="$2"
      shift 2
      ;;
    --stage=*)
      val="${1#--stage=}"
      validate_stage "${val}"
      STAGE="${val}"
      shift
      ;;
    --pod)
      [[ $# -ge 2 ]] || die_usage "--pod requires a value"
      validate_single_pod "$2"
      SINGLE_POD="$2"
      shift 2
      ;;
    --pod=*)
      val="${1#--pod=}"
      validate_single_pod "${val}"
      SINGLE_POD="${val}"
      shift
      ;;
    --pods)
      [[ $# -ge 2 ]] || die_usage "--pods requires a value"
      PODS_RAW="$2"
      parse_pods_csv "${PODS_RAW}"
      shift 2
      ;;
    --pods=*)
      PODS_RAW="${1#--pods=}"
      parse_pods_csv "${PODS_RAW}"
      shift
      ;;
    --workers)
      [[ $# -ge 2 ]] || die_usage "--workers requires a value"
      validate_workers "$2"
      WORKERS="$2"
      shift 2
      ;;
    --workers=*)
      val="${1#--workers=}"
      validate_workers "${val}"
      WORKERS="${val}"
      shift
      ;;
    --scope)
      [[ $# -ge 2 ]] || die_usage "--scope requires a value"
      validate_scope "$2"
      SCOPE="$2"
      shift 2
      ;;
    --scope=*)
      val="${1#--scope=}"
      validate_scope "${val}"
      SCOPE="${val}"
      shift
      ;;
    --cache-dir)
      [[ $# -ge 2 ]] || die_usage "--cache-dir requires a value"
      validate_media_backups_dir "--cache-dir" "$2"
      CACHE_DIR="$2"
      shift 2
      ;;
    --cache-dir=*)
      val="${1#--cache-dir=}"
      validate_media_backups_dir "--cache-dir" "${val}"
      CACHE_DIR="${val}"
      shift
      ;;
    --results-dir)
      [[ $# -ge 2 ]] || die_usage "--results-dir requires a value"
      validate_media_backups_dir "--results-dir" "$2"
      RESULTS_DIR="$2"
      RESULTS_DIR_EXPLICIT=1
      shift 2
      ;;
    --results-dir=*)
      val="${1#--results-dir=}"
      validate_media_backups_dir "--results-dir" "${val}"
      RESULTS_DIR="${val}"
      RESULTS_DIR_EXPLICIT=1
      shift
      ;;
    --engine-tag)
      [[ $# -ge 2 ]] || die_usage "--engine-tag requires a value"
      validate_engine_tag "$2"
      ENGINE_TAG="$2"
      shift 2
      ;;
    --engine-tag=*)
      val="${1#--engine-tag=}"
      validate_engine_tag "${val}"
      ENGINE_TAG="${val}"
      shift
      ;;
    --arms)
      [[ $# -ge 2 ]] || die_usage "--arms requires a value"
      validate_arms_csv "$2"
      ARMS_RAW="$2"
      shift 2
      ;;
    --arms=*)
      val="${1#--arms=}"
      validate_arms_csv "${val}"
      ARMS_RAW="${val}"
      shift
      ;;
    --baseline-results-dir)
      [[ $# -ge 2 ]] || die_usage "--baseline-results-dir requires a value"
      validate_media_backups_dir "--baseline-results-dir" "$2"
      BASELINE_RESULTS_DIR="$2"
      shift 2
      ;;
    --baseline-results-dir=*)
      val="${1#--baseline-results-dir=}"
      validate_media_backups_dir "--baseline-results-dir" "${val}"
      BASELINE_RESULTS_DIR="${val}"
      shift
      ;;
    --drive-archive)
      [[ $# -ge 2 ]] || die_usage "--drive-archive requires a value"
      validate_drive_archive_mode "$2"
      DRIVE_ARCHIVE="$2"
      shift 2
      ;;
    --drive-archive=*)
      val="${1#--drive-archive=}"
      validate_drive_archive_mode "${val}"
      DRIVE_ARCHIVE="${val}"
      shift
      ;;
    --rclone-remote)
      [[ $# -ge 2 ]] || die_usage "--rclone-remote requires a value"
      validate_rclone_remote "$2"
      RCLONE_REMOTE="$2"
      shift 2
      ;;
    --rclone-remote=*)
      val="${1#--rclone-remote=}"
      validate_rclone_remote "${val}"
      RCLONE_REMOTE="${val}"
      shift
      ;;
    --vardictrust-bin)
      [[ $# -ge 2 ]] || die_usage "--vardictrust-bin requires a value"
      validate_vardictrust_bin "$2"
      VARDICTRUST_BIN_OVERRIDE="$2"
      VARDICTRUST_BIN_EXPLICIT=1
      shift 2
      ;;
    --vardictrust-bin=*)
      val="${1#--vardictrust-bin=}"
      validate_vardictrust_bin "${val}"
      VARDICTRUST_BIN_OVERRIDE="${val}"
      VARDICTRUST_BIN_EXPLICIT=1
      shift
      ;;
    --gcp-burst)
      [[ $# -ge 2 ]] || die_usage "--gcp-burst requires a value"
      validate_gcp_burst_mode "$2"
      GCP_BURST="$2"
      shift 2
      ;;
    --gcp-burst=*)
      val="${1#--gcp-burst=}"
      validate_gcp_burst_mode "${val}"
      GCP_BURST="${val}"
      shift
      ;;
    --confirm-gcp-budget-usd)
      [[ $# -ge 2 ]] || die_usage "--confirm-gcp-budget-usd requires a value"
      validate_gcp_budget_usd "$2"
      GCP_BUDGET_USD="$2"
      shift 2
      ;;
    --confirm-gcp-budget-usd=*)
      val="${1#--confirm-gcp-budget-usd=}"
      validate_gcp_budget_usd "${val}"
      GCP_BUDGET_USD="${val}"
      shift
      ;;
    --oci-burst)
      [[ $# -ge 2 ]] || die_usage "--oci-burst requires a value"
      validate_oci_burst_mode "$2"
      OCI_BURST="$2"
      shift 2
      ;;
    --oci-burst=*)
      val="${1#--oci-burst=}"
      validate_oci_burst_mode "${val}"
      OCI_BURST="${val}"
      shift
      ;;
    --confirm-oci-budget-usd)
      [[ $# -ge 2 ]] || die_usage "--confirm-oci-budget-usd requires a value"
      validate_oci_budget_usd "$2"
      OCI_BUDGET_USD="$2"
      shift 2
      ;;
    --confirm-oci-budget-usd=*)
      val="${1#--confirm-oci-budget-usd=}"
      validate_oci_budget_usd "${val}"
      OCI_BUDGET_USD="${val}"
      shift
      ;;
    --confirm-owner-approved)
      CONFIRM_OWNER_APPROVED=1
      shift
      ;;
    --verify|--verify-only)
      VERIFY_ONLY=1
      shift
      ;;
    --dry-run|--dry-run-only)
      DRY_RUN=1
      shift
      ;;
    *)
      die_usage "Unknown argument '$1'"
      ;;
  esac
done

# Cross-option validation (runs unconditionally before dry-run or lock)
if [[ -n "${SINGLE_POD}" && -n "${PODS_RAW}" ]]; then
  die_usage "Pass either --pod or --pods, not both"
fi
if [[ -n "${SINGLE_POD}" ]]; then
  POD_LIST=("${SINGLE_POD}")
fi

if [[ "${OCI_BURST}" != "off" && "${GCP_BURST}" != "off" ]]; then
  die_usage "Cannot combine non-off --oci-burst=${OCI_BURST} with --gcp-burst=${GCP_BURST}; choose at most one burst provider"
fi

if [[ "${GCP_BURST}" != "off" ]]; then
  if [[ -z "${GCP_BUDGET_USD}" ]]; then
    die_usage "--gcp-burst=${GCP_BURST} requires explicit --confirm-gcp-budget-usd <= 50"
  fi
  validate_gcp_budget_usd "${GCP_BUDGET_USD}"
fi

if [[ "${OCI_BURST}" == "phase1" || "${OCI_BURST}" == "rerun" || "${OCI_BURST}" == "smoke-live" ]]; then
  if [[ -z "${OCI_BUDGET_USD}" ]]; then
    die_usage "--oci-burst=${OCI_BURST} requires explicit --confirm-oci-budget-usd <= 270.00"
  fi
  validate_oci_budget_usd "${OCI_BUDGET_USD}"
fi

if [[ "${OCI_BURST}" == "rerun" && -z "${ENGINE_TAG}" ]]; then
  die_usage "--oci-burst=rerun requires explicit --engine-tag <tag>"
fi

if [[ -n "${ENGINE_TAG}" ]]; then
  RUN_ROOT="${CACHE_DIR}/runs/${ENGINE_TAG}"
else
  RUN_ROOT="${CACHE_DIR}"
fi
LEDGER_PATH="${RUN_ROOT}/checkpoint_ledger.jsonl"

if [[ -z "${RESULTS_DIR}" ]]; then
  RESULTS_DIR="${RUN_ROOT}/results"
fi
validate_media_backups_dir "--cache-dir" "${CACHE_DIR}"
validate_media_backups_dir "--results-dir" "${RESULTS_DIR}"
if [[ -n "${BASELINE_RESULTS_DIR}" ]]; then
  validate_media_backups_dir "--baseline-results-dir" "${BASELINE_RESULTS_DIR}"
fi

if [[ "${BOOTSTRAP}" -eq 0 && "${VERIFY_ONLY}" -eq 0 && -z "${STAGE}" && "${#POD_LIST[@]}" -eq 0 && "${OCI_BURST}" == "off" ]]; then
  die_usage "Specify at least one action: --stage <stage>, --bootstrap, --verify, --pods <list>, or --oci-burst=<mode>"
fi

case "${STAGE}" in
  materialize-pod|compute-pod|harvest-goldens|evict-pod)
    if [[ "${#POD_LIST[@]}" -eq 0 ]]; then
      die_usage "--stage ${STAGE} requires --pod <pod> or --pods <list>"
    fi
    ;;
esac

resolve_python_bin() {
  if [[ -x "${CACHE_DIR}/venv/bin/python" ]]; then
    printf '%s\n' "${CACHE_DIR}/venv/bin/python"
  elif [[ -x "${DEFAULT_CACHE_DIR}/venv/bin/python" ]]; then
    printf '%s\n' "${DEFAULT_CACHE_DIR}/venv/bin/python"
  else
    command -v python3
  fi
}

PYTHON_BIN="$(resolve_python_bin)"
if [[ -n "${VARDICTRUST_BIN_OVERRIDE}" ]]; then
  VARDICTRUST_BIN="${VARDICTRUST_BIN_OVERRIDE}"
else
  VARDICTRUST_BIN="${VARDICTRUST_BIN:-${DEFAULT_VARDICTRUST_BIN}}"
fi
validate_vardictrust_bin "${VARDICTRUST_BIN}"

# Zero-spill sandbox environment variables (strictly under $CACHE_DIR)
export STUDY_CACHE_DIR="${CACHE_DIR}"
export TMPDIR="${CACHE_DIR}/tmp"
export TMP="${CACHE_DIR}/tmp"
export TEMP="${CACHE_DIR}/tmp"
export MPLCONFIGDIR="${CACHE_DIR}/tmp/mplconfig"
export PYTHONPATH="${SCRIPT_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
export VARDICTRUST_BIN
export STUDY_ENGINE_TAG="${ENGINE_TAG}"
export STUDY_ARMS_FILTER="${ARMS_RAW}"
export STUDY_BASELINE_RESULTS_DIR="${BASELINE_RESULTS_DIR}"
export STUDY_DRIVE_ARCHIVE="${DRIVE_ARCHIVE}"
export STUDY_RCLONE_REMOTE="${RCLONE_REMOTE}"
export STUDY_OCI_BURST="${OCI_BURST}"
export STUDY_OCI_BUDGET_USD="${OCI_BUDGET_USD}"

# Top-level study_compute.lock exclusive flock (skipped under --dry-run / --dry-run-only
# AND strictly skipped under standalone --stage drive-sync so Drive backups run lock-free
# alongside live Plane 0).
LOCK_FILE="${CACHE_DIR}/study_compute.lock"
cleanup_lock() {
  if [[ -n "${STUDY_LOCK_FD}" ]]; then
    exec {STUDY_LOCK_FD}>&- || true
    STUDY_LOCK_FD=""
  fi
}
trap cleanup_lock EXIT

acquire_top_level_lock() {
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    return 0
  fi
  if [[ "${STAGE}" == "drive-sync" && "${BOOTSTRAP}" -eq 0 && "${VERIFY_ONLY}" -eq 0 && "${OCI_BURST}" == "off" ]]; then
    mkdir -p "${CACHE_DIR}" "${CACHE_DIR}/tmp" "${CACHE_DIR}/tmp/mplconfig"
    return 0
  fi
  if [[ "${OCI_BURST}" == "drain" && -z "${STAGE}" && "${BOOTSTRAP}" -eq 0 && "${VERIFY_ONLY}" -eq 0 && "${#POD_LIST[@]}" -eq 0 && -z "${SINGLE_POD}" ]]; then
    mkdir -p "${CACHE_DIR}" "${CACHE_DIR}/tmp" "${CACHE_DIR}/tmp/mplconfig"
    return 0
  fi
  mkdir -p "${CACHE_DIR}" "${CACHE_DIR}/tmp" "${CACHE_DIR}/tmp/mplconfig" "${RESULTS_DIR}"
  exec {STUDY_LOCK_FD}>>"${LOCK_FILE}"
  if ! flock -n "${STUDY_LOCK_FD}"; then
    printf 'ERROR: could not acquire exclusive flock on %s (another study worker is active)\n' "${LOCK_FILE}" >&2
    exit 3
  fi
}

run_cmd() {
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '[DRY-RUN]'
    local arg
    for arg in "$@"; do
      printf ' %q' "${arg}"
    done
    printf '\n'
    return 0
  fi
  "$@"
}

# ---------------------------------------------------------------------------
# Stage implementations (quoted bash arrays only; child workers receive --lock-held)
# ---------------------------------------------------------------------------

run_seed_baseline_if_configured() {
  if [[ -z "${BASELINE_RESULTS_DIR}" ]]; then
    return 0
  fi
  printf '[SEED] Seeding frozen baseline Arm_A/Arm_SoC summaries from %s -> %s\n' \
    "${BASELINE_RESULTS_DIR}" "${RESULTS_DIR}"
  local -a seed_cmd=(
    "${PYTHON_BIN}"
    -c
    'import json, sys; from lib.caller_arms import seed_baseline_summaries; rep = seed_baseline_summaries(sys.argv[1], sys.argv[2]); print(json.dumps(rep))'
    "${BASELINE_RESULTS_DIR}"
    "${RESULTS_DIR}"
  )
  run_cmd "${seed_cmd[@]}"
}

run_bootstrap() {
  printf '[STAGE bootstrap] Initializing zero-spill sandbox under %s (run_root=%s)\n' "${CACHE_DIR}" "${RUN_ROOT}"
  local -a mkdir_cmd=(
    mkdir -p
    "${CACHE_DIR}/tmp"
    "${CACHE_DIR}/tmp/mplconfig"
    "${CACHE_DIR}/shards"
    "${CACHE_DIR}/logs"
    "${RUN_ROOT}/calls"
    "${RUN_ROOT}/stats"
    "${RESULTS_DIR}"
  )
  run_cmd "${mkdir_cmd[@]}"

  local -a introspect_cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.engine_introspector"
    --repo-root "${REPO_ROOT}"
    --bin "${VARDICTRUST_BIN}"
    --out "${RESULTS_DIR}/engine_capabilities.json"
  )
  if [[ "${VARDICTRUST_BIN_EXPLICIT}" -eq 1 || -n "${ENGINE_TAG}" ]]; then
    introspect_cmd+=(--allow-detached-bin)
  fi
  run_cmd "${introspect_cmd[@]}"
  run_seed_baseline_if_configured
}

run_verify() {
  printf '[STAGE verify] Validating Plane-0 manifest and clinical study configs (cache=%s)\n' "${CACHE_DIR}"
  local -a conveyor_verify_cmd=(
    "${PYTHON_BIN}"
    "${CONVEYOR_PY}"
    verify
    --cache-dir "${CACHE_DIR}"
    --manifest "${MANIFEST_PATH}"
  )
  run_cmd "${conveyor_verify_cmd[@]}"

  local -a config_verify_cmd=(
    "${PYTHON_BIN}"
    -c
    'import json, sys; from lib.cohort_stager import load_claims_matrix; from lib.rca_classifier import load_rca_taxonomy; from lib.hypothesis_probes import load_hypothesis_registry; rows = load_claims_matrix(); tax = load_rca_taxonomy(); reg = load_hypothesis_registry(); print(json.dumps({"verified": True, "cohort_rows": len(rows), "rca_subcodes": len(tax["subcodes"]), "hypotheses": len(reg["hypotheses"])}))'
  )
  run_cmd "${config_verify_cmd[@]}"
}

run_gate_g_issue185() {
  printf '[GATE] Stage-1 Gate G (Issue #185 --compat=off perf_budget via HP-14 + harness/perf_budget.py)\n'
  local -a gate_g_cmd=(
    "${PYTHON_BIN}"
    -c
    'import pathlib, sys; from lib.hypothesis_probes import run_hypothesis_probes; cache_dir, out_dir, bin_path, repo_root = sys.argv[1:5]; rr = pathlib.Path(repo_root); probe_inputs = {"HP-14": {"name": "issue185_colo829_s3_live", "bam_path": str(rr / "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam"), "bed_path": str(rr / "harness/slices/s3.bed"), "fasta_path": str(rr / "VarDictJava/testdata/fastas/hg19.fa"), "repeats": 3}}; p = run_hypothesis_probes(cache_dir=cache_dir, out_dir=out_dir, hypothesis_ids=["HP-14"], probe_inputs=probe_inputs, bin_path=bin_path, repo_root=repo_root, tolerance_pct=10.0); print(p)'
    "${CACHE_DIR}"
    "${RESULTS_DIR}/gate_g"
    "${VARDICTRUST_BIN}"
    "${REPO_ROOT}"
    --lock-held
  )
  run_cmd "${gate_g_cmd[@]}"
}

run_materialize_pod() {
  local pod="$1"
  printf '[POD %s] materialize-pod (cache=%s, drive-archive=%s, remote=%s, lock-held)\n' \
    "${pod}" "${CACHE_DIR}" "${DRIVE_ARCHIVE}" "${RCLONE_REMOTE}"
  local -a cmd=(
    "${PYTHON_BIN}"
    -c
    'import json, sys; from lib.cohort_stager import materialize_pod; pod_id, cache_dir, drive_archive, rclone_remote = sys.argv[1:5]; pm = materialize_pod(pod_id, cache_dir, dry_run=False, lock_held=True, drive_archive=drive_archive, rclone_remote=rclone_remote); print(json.dumps({"pod_id": pm.pod_id, "items": len(pm.items), "active_bytes": pm.active_bytes, "drive_archive": drive_archive, "rclone_remote": rclone_remote}))'
    "${pod}"
    "${CACHE_DIR}"
    "${DRIVE_ARCHIVE}"
    "${RCLONE_REMOTE}"
    --lock-held
  )
  run_cmd "${cmd[@]}"
}

run_compute_pod() {
  local pod="$1"
  run_seed_baseline_if_configured
  printf '[POD %s] compute-pod (cache=%s, results=%s, engine-tag=%s, arms=%s, workers=%s, gcp-burst=%s, lock-held)\n' \
    "${pod}" "${CACHE_DIR}" "${RESULTS_DIR}" "${ENGINE_TAG:-default}" "${ARMS_RAW:-all}" "${WORKERS}" "${GCP_BURST}"
  local -a cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.oci_colocated_orchestrator"
    "compute-pod"
    "--pod"
    "${pod}"
    "--manifest"
    "${MANIFEST_PATH}"
    "--cache-dir"
    "${CACHE_DIR}"
    "--engine-tag"
    "${ENGINE_TAG:-v1.3.x-baseline}"
    "--vardictrust-bin"
    "${VARDICTRUST_BIN}"
    "--drive-archive"
    "${DRIVE_ARCHIVE}"
    "--rclone-remote"
    "${RCLONE_REMOTE}"
    "--compute-only"
    "--lock-held"
  )
  if [[ -n "${ARMS_RAW}" ]]; then
    cmd+=("--arms" "${ARMS_RAW}")
  fi
  if [[ -n "${BASELINE_RESULTS_DIR}" ]]; then
    cmd+=("--baseline-results-dir" "${BASELINE_RESULTS_DIR}")
  fi
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    cmd+=("--dry-run")
  fi
  run_cmd "${cmd[@]}"
}

run_harvest_goldens() {
  local pod="$1"
  printf '[POD %s] harvest-goldens (G1-G4 gates, cache=%s, lock-held)\n' "${pod}" "${CACHE_DIR}"
  local -a cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.oci_colocated_orchestrator"
    "harvest-goldens"
    "--pod"
    "${pod}"
    "--manifest"
    "${MANIFEST_PATH}"
    "--cache-dir"
    "${CACHE_DIR}"
    "--engine-tag"
    "${ENGINE_TAG:-v1.3.x-baseline}"
    "--vardictrust-bin"
    "${VARDICTRUST_BIN}"
    "--lock-held"
  )
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    cmd+=("--dry-run")
  fi
  run_cmd "${cmd[@]}"
}

run_evict_pod() {
  local pod="$1"
  printf '[POD %s] evict-pod (COMPLETED && HARVESTED guard, cache=%s, ledger=%s, drive-archive=%s, remote=%s, lock-held)\n' \
    "${pod}" "${CACHE_DIR}" "${LEDGER_PATH}" "${DRIVE_ARCHIVE}" "${RCLONE_REMOTE}"
  local -a cmd=(
    "${PYTHON_BIN}"
    -c
    'import json, sys; from pathlib import Path; from lib.cohort_stager import evict_pod; from lib.resource_governor import CheckpointLedger; pod_id, cache_dir, ledger_path, drive_archive, rclone_remote = sys.argv[1:6]; ledger = CheckpointLedger(Path(ledger_path)); evicted = evict_pod(pod_id, cache_dir, ledger, lock_held=True, drive_archive=drive_archive, rclone_remote=rclone_remote); print(json.dumps({"pod_id": pod_id, "ledger_path": ledger_path, "drive_archive": drive_archive, "rclone_remote": rclone_remote, "evicted_count": len(evicted)}))'
    "${pod}"
    "${CACHE_DIR}"
    "${LEDGER_PATH}"
    "${DRIVE_ARCHIVE}"
    "${RCLONE_REMOTE}"
    --lock-held
  )
  run_cmd "${cmd[@]}"
}

run_pod_lifecycle() {
  local pod="$1"
  run_materialize_pod "${pod}"
  run_compute_pod "${pod}"
  run_harvest_goldens "${pod}"
  run_evict_pod "${pod}"
}

run_pilot_audit() {
  printf '[STAGE pilot-audit] Auditing Gate G (Issue #185) + pilot pods P1..P3 receipts (lock-held)\n'
  local -a cmd=(
    "${PYTHON_BIN}"
    -c
    'import json, sys; from pathlib import Path; cache_dir, results_dir = sys.argv[1:3]; gate_g = Path(cache_dir) / "perf_budget_issue185" / "perf_budget_result.json"; print(json.dumps({"stage": "pilot-audit", "gate_g_present": gate_g.is_file(), "results_dir": results_dir, "lock_held": True}))'
    "${CACHE_DIR}"
    "${RESULTS_DIR}"
    --lock-held
  )
  run_cmd "${cmd[@]}"
}

resolve_shard_claims() {
  local scope="$1"
  case "${scope}" in
    all|full|claims|primary)
      printf '%s\n' C01 C02 C03 C04 C05 C06 C07 C08 C09 C10 C11 C12 C13 C14 C15 C16 C17 C18
      ;;
    pilot|p1-p3)
      printf '%s\n' C01 C02 C04 C05 C06 C07 C09 C10 C12 C13 C14 C15 C16 C17 C18
      ;;
    remaining)
      printf '%s\n' C03 C08 C11
      ;;
    companion)
      printf '%s\n' HPC
      ;;
    *)
      local -a explicit=()
      IFS=',' read -r -a explicit <<< "${scope}"
      local c
      for c in "${explicit[@]}"; do
        printf '%s\n' "${c}"
      done
      ;;
  esac
}

run_precompute_shards() {
  run_seed_baseline_if_configured
  printf '[STAGE precompute-shards] Pre-computing Plane 2A claim shards (scope=%s, workers=%s, lock-held)\n' \
    "${SCOPE}" "${WORKERS}"
  local -a claims=()
  mapfile -t claims < <(resolve_shard_claims "${SCOPE}")

  local -a active_pids=()
  local failed=0
  local cid
  for cid in "${claims[@]}"; do
    local -a shard_cmd=(
      "${PYTHON_BIN}"
      "-m"
      "lib.run_claim_shard"
      "--claim"
      "${cid}"
      "--results-dir"
      "${RESULTS_DIR}"
      "--cache-dir"
      "${CACHE_DIR}"
      "--lock-held"
    )
    if [[ "${DRY_RUN}" -eq 1 || "${WORKERS}" -le 1 ]]; then
      run_cmd "${shard_cmd[@]}"
    else
      "${shard_cmd[@]}" &
      active_pids+=("$!")
      if (( ${#active_pids[@]} >= WORKERS )); then
        if ! wait "${active_pids[0]}"; then
          failed=1
        fi
        active_pids=("${active_pids[@]:1}")
      fi
    fi
  done

  if (( ${#active_pids[@]} > 0 )); then
    local pid
    for pid in "${active_pids[@]}"; do
      if ! wait "${pid}"; then
        failed=1
      fi
    done
  fi
  if [[ "${failed}" -ne 0 ]]; then
    printf 'ERROR: one or more precompute-shards workers failed\n' >&2
    exit 1
  fi
}

run_plane0_prebake() {
  local pods_csv="P0,P1"
  if [[ "${#POD_LIST[@]}" -gt 0 ]]; then
    local IFS=','
    pods_csv="${POD_LIST[*]}"
  fi
  printf '[STAGE plane0-prebake] Pre-baking pods=%s (cache=%s)\n' "${pods_csv}" "${CACHE_DIR}"
  local -a cmd=(
    "${PYTHON_BIN}"
    "${CONVEYOR_PY}"
    verify
    --cache-dir "${CACHE_DIR}"
    --manifest "${MANIFEST_PATH}"
  )
  run_cmd "${cmd[@]}"
}

run_pilot_pods() {
  local -a target_pods=("P1" "P2" "P3")
  if [[ "${#POD_LIST[@]}" -gt 0 ]]; then
    target_pods=("${POD_LIST[@]}")
  fi
  printf '[STAGE pilot-pods] Pipeline: Stage-1 Gate G (Issue #185) -> %s -> pilot-audit\n' "${target_pods[*]}"
  # Strictly schedule Stage-1 Gate G (Issue #185) BEFORE P1 -> P2 -> P3 -> pilot-audit
  run_gate_g_issue185
  local pod
  for pod in "${target_pods[@]}"; do
    run_pod_lifecycle "${pod}"
  done
  run_pilot_audit
}

run_remaining_pods() {
  local -a target_pods=("P4a" "P4b" "P5a" "P5b" "P6a" "P6b" "P7" "P8a" "P8b" "P8c" "P9" "P10a" "P10b")
  if [[ "${#POD_LIST[@]}" -gt 0 ]]; then
    target_pods=("${POD_LIST[@]}")
  fi
  printf '[STAGE remaining-pods] Pipeline: %s\n' "${target_pods[*]}"
  local pod
  for pod in "${target_pods[@]}"; do
    run_pod_lifecycle "${pod}"
  done
}

run_aggregate() {
  run_seed_baseline_if_configured
  printf '[STAGE aggregate] Aggregating Plane 1 results, LOSO ceilings (2A vs 2C, Gate E), and multi-platform Gate C (lock-held)\n'
  local -a cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.oci_colocated_orchestrator"
    "global-plane2a"
    "--cache-dir"
    "${CACHE_DIR}"
    "--engine-tag"
    "${ENGINE_TAG:-v1.3.x-baseline}"
    "--lock-held"
  )
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    cmd+=("--dry-run")
  fi
  run_cmd "${cmd[@]}"
}

run_rca() {
  printf '[STAGE rca] Running 3-category IMP/REG/GAP RCA partition and HP-01..HP-14 hypothesis probes (lock-held)\n'
  local -a cmd=(
    "${PYTHON_BIN}"
    -c
    'import json, pathlib, sys; from lib.hypothesis_probes import run_hypothesis_probes; cache_dir, results_dir, bin_path, repo_root = sys.argv[1:5]; rr = pathlib.Path(repo_root); probe_inputs = {"HP-14": {"name": "issue185_colo829_s3_live", "bam_path": str(rr / "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam"), "bed_path": str(rr / "harness/slices/s3.bed"), "fasta_path": str(rr / "VarDictJava/testdata/fastas/hg19.fa"), "repeats": 3}}; p = run_hypothesis_probes(cache_dir=cache_dir, out_dir=f"{results_dir}/probes", probe_inputs=probe_inputs, bin_path=bin_path, repo_root=repo_root); print(json.dumps({"stage": "rca", "report": str(p), "lock_held": True}))'
    "${CACHE_DIR}"
    "${RESULTS_DIR}"
    "${VARDICTRUST_BIN}"
    "${REPO_ROOT}"
    --lock-held
  )
  run_cmd "${cmd[@]}"
}

run_stage_curated_spec() {
  local out_dir="${RESULTS_DIR}/curated_spec"
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '[DRY-RUN] [STAGE stage-curated-spec] Would validate curated spec manifest under %s (0 gh calls invoked)\n' "${out_dir}"
    local -a dry_cmd=(
      "${PYTHON_BIN}"
      "-m"
      "lib.issue_generator"
      "--results-dir"
      "${RESULTS_DIR}"
      "--out-dir"
      "${out_dir}"
      "--spec-out"
      "${RESULTS_DIR}/v200_curated_spec.md"
      "--tsv-out"
      "${out_dir}/v200_curated_tickets.tsv"
      "--ledger-out"
      "${RESULTS_DIR}/v200_feature_evaluation_ledger.tsv"
      "--dry-run-only"
      "--lock-held"
    )
    run_cmd "${dry_cmd[@]}"
    return 0
  fi
  if [[ "${CONFIRM_OWNER_APPROVED}" -ne 1 ]]; then
    printf 'ERROR: --stage stage-curated-spec requires --confirm-owner-approved for non-dry-run execution (0 gh calls invoked)\n' >&2
    exit 2
  fi
  printf '[STAGE stage-curated-spec] Staging owner-approved curated spec manifest under %s (0 gh calls invoked)\n' "${out_dir}"
  local -a cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.issue_generator"
    "--results-dir"
    "${RESULTS_DIR}"
    "--out-dir"
    "${out_dir}"
    "--spec-out"
    "${RESULTS_DIR}/v200_curated_spec.md"
    "--tsv-out"
    "${out_dir}/v200_curated_tickets.tsv"
    "--ledger-out"
    "${RESULTS_DIR}/v200_feature_evaluation_ledger.tsv"
    "--confirm-owner-approved"
    "--lock-held"
  )
  run_cmd "${cmd[@]}"
}

run_slides() {
  local out_dir="${RESULTS_DIR}/slides"
  printf '[STAGE slides] Rendering publication figures and slides under %s (MPLCONFIGDIR=%s, lock-held)\n' \
    "${out_dir}" "${MPLCONFIGDIR}"
  local -a cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.build_slide_deck"
    "--results-dir"
    "${RESULTS_DIR}"
    "--out-dir"
    "${out_dir}"
    "--cache-dir"
    "${CACHE_DIR}"
    "--lock-held"
  )
  run_cmd "${cmd[@]}"
}

run_drive_sync() {
  if [[ "${DRIVE_ARCHIVE}" == "off" || "${DRIVE_ARCHIVE}" == "restore-only" ]]; then
    printf '[STAGE drive-sync] Skipping Drive backup (--drive-archive=%s)\n' "${DRIVE_ARCHIVE}"
    return 0
  fi

  printf '[STAGE drive-sync] Lock-free read-only backup of finalized non-.part artifacts -> remote=%s (mode=%s, cache=%s)\n' \
    "${RCLONE_REMOTE}" "${DRIVE_ARCHIVE}" "${CACHE_DIR}"

  if [[ "${DRY_RUN}" -eq 0 ]]; then
    local -a check_remote_cmd=(
      "${PYTHON_BIN}"
      -c
      'import sys; from lib.drive_archive import is_rclone_remote_configured; raise SystemExit(0 if is_rclone_remote_configured(sys.argv[1], cache_dir=sys.argv[2]) else 1)'
      "${RCLONE_REMOTE}"
      "${CACHE_DIR}"
    )
    if ! "${check_remote_cmd[@]}"; then
      if [[ "${DRIVE_ARCHIVE}" == "on" ]]; then
        printf 'ERROR: --stage drive-sync --drive-archive=on requires configured rclone remote %s under %s/xdg_config/rclone/rclone.conf\n' \
          "${RCLONE_REMOTE}" "${CACHE_DIR}" >&2
        exit 1
      fi
      printf '[STAGE drive-sync] Skipping Drive backup: remote %s is not configured (--drive-archive=auto)\n' \
        "${RCLONE_REMOTE}"
      return 0
    fi
  fi

  # 1. Finalized non-.part requires_any_prep manifest items (+ generated sidecars)
  if [[ "${#POD_LIST[@]}" -gt 0 ]]; then
    local pod
    for pod in "${POD_LIST[@]}"; do
      local -a push_pod_cmd=(
        "${PYTHON_BIN}"
        "-m"
        "lib.drive_archive"
        "push-pod"
        "--pod"
        "${pod}"
        "--cache-dir"
        "${CACHE_DIR}"
        "--manifest"
        "${MANIFEST_PATH}"
        "--remote"
        "${RCLONE_REMOTE}"
      )
      run_cmd "${push_pod_cmd[@]}"
    done
  else
    local -a push_all_cmd=(
      "${PYTHON_BIN}"
      "-m"
      "lib.drive_archive"
      "push-pod"
      "--cache-dir"
      "${CACHE_DIR}"
      "--manifest"
      "${MANIFEST_PATH}"
      "--remote"
      "${RCLONE_REMOTE}"
    )
    run_cmd "${push_all_cmd[@]}"
  fi

  # 2. VDB cSRA refseq cache ($CACHE_DIR/ncbi/public/refseq/)
  if [[ "${DRY_RUN}" -eq 1 || -d "${CACHE_DIR}/ncbi/public/refseq" ]]; then
    local -a push_refseq_cmd=(
      "${PYTHON_BIN}"
      "-m"
      "lib.drive_archive"
      "push-refseq"
      "--cache-dir"
      "${CACHE_DIR}"
      "--remote"
      "${RCLONE_REMOTE}"
    )
    run_cmd "${push_refseq_cmd[@]}"
  fi

  # 3. G1-G4 harvested goldens ($CACHE_DIR/goldens/, strictly excluding .part/.tmp/.aria2/.lock)
  if [[ "${DRY_RUN}" -eq 1 || -d "${CACHE_DIR}/goldens" ]]; then
    local -a push_goldens_cmd=(
      "${PYTHON_BIN}"
      -c
      'import json, sys; from lib.drive_archive import sync_goldens_to_drive; cache_dir, remote = sys.argv[1:3]; rep = sync_goldens_to_drive(cache_dir=cache_dir, remote=remote); print(json.dumps(rep, sort_keys=True)); raise SystemExit(0 if rep.get("ok") else 1)'
      "${CACHE_DIR}"
      "${RCLONE_REMOTE}"
    )
    run_cmd "${push_goldens_cmd[@]}"
  fi

  # 4. Versioned run outputs ($CACHE_DIR/runs/<engine_tag>/ or explicit/default $RESULTS_DIR)
  if [[ -n "${ENGINE_TAG}" ]]; then
    if [[ "${RESULTS_DIR_EXPLICIT}" -eq 1 ]]; then
      if [[ "${DRY_RUN}" -eq 1 || -d "${RESULTS_DIR}" ]]; then
        local -a push_run_explicit_cmd=(
          "${PYTHON_BIN}"
          "-m"
          "lib.drive_archive"
          "push-run"
          "--engine-tag"
          "${ENGINE_TAG}"
          "--source-dir"
          "${RESULTS_DIR}"
          "--cache-dir"
          "${CACHE_DIR}"
          "--remote"
          "${RCLONE_REMOTE}"
        )
        run_cmd "${push_run_explicit_cmd[@]}"
      fi
    elif [[ "${DRY_RUN}" -eq 1 || -d "${CACHE_DIR}/runs/${ENGINE_TAG}" ]]; then
      local -a push_run_cmd=(
        "${PYTHON_BIN}"
        "-m"
        "lib.drive_archive"
        "push-run"
        "--engine-tag"
        "${ENGINE_TAG}"
        "--cache-dir"
        "${CACHE_DIR}"
        "--remote"
        "${RCLONE_REMOTE}"
      )
      run_cmd "${push_run_cmd[@]}"
    fi
  elif [[ "${DRY_RUN}" -eq 1 || -d "${RESULTS_DIR}" ]]; then
    local -a push_results_cmd=(
      "${PYTHON_BIN}"
      "-m"
      "lib.drive_archive"
      "push-run"
      "--engine-tag"
      "default-results"
      "--source-dir"
      "${RESULTS_DIR}"
      "--cache-dir"
      "${CACHE_DIR}"
      "--remote"
      "${RCLONE_REMOTE}"
    )
    run_cmd "${push_results_cmd[@]}"
  fi
}

run_oci_burst() {
  local subcmd=""
  case "${OCI_BURST}" in
    phase1)
      subcmd="run-phase1"
      ;;
    rerun)
      subcmd="run-rerun"
      ;;
    drain)
      subcmd="drain-loop"
      ;;
    teardown-paid)
      subcmd="teardown-paid"
      ;;
    smoke-live)
      subcmd="smoke-live"
      ;;
    *)
      return 0
      ;;
  esac
  local eff_drive_archive="${DRIVE_ARCHIVE}"
  if [[ "${OCI_BURST}" == "rerun" ]]; then
    eff_drive_archive="restore-only"
  fi
  printf '[OCI-BURST %s] Dispatching lib.oci_burst_cli %s (cache=%s, engine-tag=%s, drive-archive=%s, remote=%s)\n' \
    "${OCI_BURST}" "${subcmd}" "${CACHE_DIR}" "${ENGINE_TAG:-default}" "${eff_drive_archive}" "${RCLONE_REMOTE}"
  local -a oci_cmd=(
    "${PYTHON_BIN}"
    "-m"
    "lib.oci_burst_cli"
    "${subcmd}"
    "--manifest"
    "${MANIFEST_PATH}"
    "--cache-dir"
    "${CACHE_DIR}"
    "--vardictrust-bin"
    "${VARDICTRUST_BIN}"
    "--drive-archive"
    "${eff_drive_archive}"
    "--rclone-remote"
    "${RCLONE_REMOTE}"
  )
  if [[ "${OCI_BURST}" == "drain" && "${VARDICTRUST_CLOUD_BURST:-0}" == "1" ]]; then
    oci_cmd+=("--auth" "instance_principal")
  fi
  if [[ -n "${ENGINE_TAG}" ]]; then
    oci_cmd+=("--engine-tag" "${ENGINE_TAG}")
  fi
  if [[ -n "${ARMS_RAW}" ]]; then
    oci_cmd+=("--arms" "${ARMS_RAW}")
  fi
  if [[ -n "${BASELINE_RESULTS_DIR}" ]]; then
    oci_cmd+=("--baseline-results-dir" "${BASELINE_RESULTS_DIR}")
  fi
  if [[ -n "${OCI_BUDGET_USD}" ]]; then
    oci_cmd+=("--confirm-oci-budget-usd" "${OCI_BUDGET_USD}")
  fi
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    oci_cmd+=("--dry-run")
  fi
  run_cmd "${oci_cmd[@]}"
}

# ---------------------------------------------------------------------------
# Main execution flow
# ---------------------------------------------------------------------------
acquire_top_level_lock

if [[ "${BOOTSTRAP}" -eq 1 ]]; then
  run_bootstrap
fi

if [[ "${VERIFY_ONLY}" -eq 1 ]]; then
  run_verify
  exit 0
fi

if [[ -n "${STAGE}" ]]; then
  case "${STAGE}" in
    plane0-prebake)
      run_plane0_prebake
      ;;
    pilot-pods)
      run_pilot_pods
      ;;
    remaining-pods)
      run_remaining_pods
      ;;
    precompute-shards)
      run_precompute_shards
      ;;
    materialize-pod)
      for pod in "${POD_LIST[@]}"; do
        run_materialize_pod "${pod}"
      done
      ;;
    compute-pod)
      for pod in "${POD_LIST[@]}"; do
        run_compute_pod "${pod}"
      done
      ;;
    harvest-goldens)
      for pod in "${POD_LIST[@]}"; do
        run_harvest_goldens "${pod}"
      done
      ;;
    evict-pod)
      for pod in "${POD_LIST[@]}"; do
        run_evict_pod "${pod}"
      done
      ;;
    pilot-audit)
      run_pilot_audit
      ;;
    aggregate)
      run_aggregate
      ;;
    rca)
      run_rca
      ;;
    stage-curated-spec)
      run_stage_curated_spec
      ;;
    slides)
      run_slides
      ;;
    drive-sync)
      run_drive_sync
      ;;
  esac
elif [[ "${#POD_LIST[@]}" -gt 0 ]]; then
  printf '[PODS] Executing pod lifecycle for: %s\n' "${POD_LIST[*]}"
  for pod in "${POD_LIST[@]}"; do
    run_pod_lifecycle "${pod}"
  done
fi

if [[ "${OCI_BURST}" != "off" ]]; then
  run_oci_burst
fi
