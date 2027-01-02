#!/usr/bin/env bash
set -euo pipefail

# Launch <=32-vCPU GCP Spot worker (vt-wgs-std-1) for lossless markdup + locked v1.3.x-baseline WGS reruns.
# Enforces zero-out-of-pocket constraints ($0.00 card spend on $300 credit expiring 2027-03-29):
#   - SPOT provisioning, max-run-duration=24h, instance-termination-action=DELETE, boot-disk-auto-delete
#   - Global CPUS_ALL_REGIONS=32 preflight check (refuses to launch while vt-soc-cpu-1 holds 32/32 vCPUs)
#   - rclone.conf copied strictly via SCP into 0700 tmpfs (/run/vardictrust-rclone, 0600 ubuntu:ubuntu)
#   - samtools 1.24 + use_tok=0 check + exact locked baseline binary SHA256 check
#   - Immediate gcp_zero_spend_guard.py verification after VM creation

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT="${GCP_PROJECT:?Set GCP_PROJECT}"
ACCOUNT="${GCP_ACCOUNT:?Set GCP_ACCOUNT}"
STUDY_CACHE_DIR="${STUDY_CACHE_DIR:-/mnt/media_backups/vardictrust-clinical-v2-study-cache}"
STUDY_REPO_DIR="${STUDY_REPO_DIR:-/mnt/media_backups/VarDictRust-clinical-v2-study}"
VM_NAME="vt-wgs-std-1"
MACHINE_TYPE="c2d-standard-32"
ZONES=("us-west1-b" "us-central1-a")
LOCAL_SSDS=""
SOFT_BUDGET_CAP_USD="160.0"
OVERRIDE_SOFT_CAP=0
PEER_GPU_IP=""
INCLUDE_HYBRID_P1_P2=0
UPLOAD_HIGH_DUP_CRAMS=0
UPLOAD_MARKDUP_GCS=1
SELECTIVE_ARM_A=0
RESUME_FROM_GCS=0
GCLOUD_BIN="${GCLOUD_BIN:-$(command -v gcloud)}"

SCRATCH_DIR="${GCP_STATE_DIR:-${STUDY_CACHE_DIR}/logs}"
SSH_KEY="${SSH_KEY:-${STUDY_CACHE_DIR}/xdg_config/ssh/vm_ed25519}"
SSH_META="${SSH_META:-${STUDY_CACHE_DIR}/xdg_config/ssh/gcp_ssh_keys.txt}"
RCLONE_CONF="${RCLONE_CONF:-${STUDY_CACHE_DIR}/xdg_config/rclone/rclone.conf}"
GCS_SA_KEY="${GCS_SA_KEY:-${STUDY_CACHE_DIR}/xdg_config/gcp/vt_gcs_stage_sa.json}"
WORKER_PY="${SCRIPT_DIR}/gcp_wgs_std_worker.py"
GUARD_PY="${SCRIPT_DIR}/gcp_zero_spend_guard.py"
GUARD_STATUS_JSON="${STUDY_CACHE_DIR}/logs/gcp_zero_spend_guard_status.json"
CACHE_PY="${CACHE_PY:-${STUDY_CACHE_DIR}/venv/bin/python}"
STUDY_SUBDIR="${STUDY_REPO_DIR}/benchmarks/clinical-v2-study"
BASELINE_BIN="${BASELINE_BIN:-${STUDY_CACHE_DIR}/cargo-target/release/vardictrust-v1.3.x-baseline}"
GATE_G_BIN="${GATE_G_BIN:-${STUDY_CACHE_DIR}/cargo-target/release/vardictrust-gate-g}"

EXPECTED_BASELINE_SHA="88832f10b1aa8449b4708b91e5e157a66ec86907f3b04ec6327a4878d5e7dc4b"
EXPECTED_GATE_G_SHA="dd6f8e72ab39a56489c14e8786ce208d5330bf6a3c02abe70fa7c44a64a3a494"

PULL_BWA_INDEXES=0
DATASETS_ARG=""
DRY_RUN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --datasets)
      DATASETS_ARG="$2"
      shift 2
      ;;
    --pull-bwa-indexes)
      PULL_BWA_INDEXES=1
      shift
      ;;
    --machine-type)
      MACHINE_TYPE="$2"
      shift 2
      ;;
    --vm-name)
      VM_NAME="$2"
      shift 2
      ;;
    --zones)
      IFS=',' read -r -a ZONES <<< "$2"
      shift 2
      ;;
    --local-ssds)
      LOCAL_SSDS="$2"
      shift 2
      ;;
    --soft-budget-cap-usd)
      SOFT_BUDGET_CAP_USD="$2"
      shift 2
      ;;
    --override-soft-cap)
      OVERRIDE_SOFT_CAP=1
      shift
      ;;
    --peer-gpu-ip)
      PEER_GPU_IP="$2"
      shift 2
      ;;
    --include-hybrid-p1-p2)
      INCLUDE_HYBRID_P1_P2=1
      shift
      ;;
    --upload-high-dup-crams)
      UPLOAD_HIGH_DUP_CRAMS=1
      shift
      ;;
    --no-upload-markdup-gcs)
      UPLOAD_MARKDUP_GCS=0
      shift
      ;;
    --selective-arm-a)
      SELECTIVE_ARM_A=1
      shift
      ;;
    --resume-from-gcs)
      RESUME_FROM_GCS=1
      shift
      ;;
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    *)
      echo "Unknown flag: $1" >&2
      exit 2
      ;;
  esac
done

REQ_VCPUS="${MACHINE_TYPE##*-}"
[[ "${REQ_VCPUS}" =~ ^[0-9]+$ ]] || { echo "Cannot infer vCPUs from machine-type=${MACHINE_TYPE}" >&2; exit 2; }
if [[ -z "${LOCAL_SSDS}" ]]; then
  LOCAL_SSDS=4
fi

export CLOUDSDK_METRICS_ENVIRONMENT="${CLOUDSDK_METRICS_ENVIRONMENT:+$CLOUDSDK_METRICS_ENVIRONMENT }datacloud.antigravity"
export CLOUDSDK_BILLING_QUOTA_PROJECT="${PROJECT}"

gcloud_cmd() {
  "${GCLOUD_BIN}" --account="${ACCOUNT}" --project="${PROJECT}" "$@"
}

# 1. Verify local prerequisites & exact baseline binary hashes before touching GCP.
for f in "${SSH_KEY}" "${SSH_META}" "${RCLONE_CONF}" "${WORKER_PY}" "${GUARD_PY}" "${BASELINE_BIN}" "${GATE_G_BIN}"; do
  [[ -f "${f}" ]] || { echo "Missing required file: ${f}" >&2; exit 1; }
done
LOCAL_B_SHA="$(sha256sum "${BASELINE_BIN}" | awk '{print $1}')"
LOCAL_G_SHA="$(sha256sum "${GATE_G_BIN}" | awk '{print $1}')"
[[ "${LOCAL_B_SHA}" == "${EXPECTED_BASELINE_SHA}" ]] || { echo "Baseline sha mismatch: ${LOCAL_B_SHA}" >&2; exit 1; }
[[ "${LOCAL_G_SHA}" == "${EXPECTED_GATE_G_SHA}" ]] || { echo "Gate-G sha mismatch: ${LOCAL_G_SHA}" >&2; exit 1; }

if [[ -f "${STUDY_CACHE_DIR}/logs/gcp_emergency_halt.flag" ]]; then
  echo "Refusing launch: gcp_emergency_halt.flag is present" >&2
  exit 1
fi

# 1b. Enforce soft Phase-1 check-in spend cap ($160 default, reserving >=$90 of $250 spawn guard).
if [[ -f "${GUARD_STATUS_JSON}" && "${OVERRIDE_SOFT_CAP}" -eq 0 ]]; then
  CAP_CHECK="$("${CACHE_PY}" -c '
import json, sys
d = json.load(open(sys.argv[1]))
spend = float(d.get("guarded_spend_usd", 0.0))
cap = float(sys.argv[2])
print(f"{spend:.2f}")
sys.exit(0 if spend < cap else 1)
' "${GUARD_STATUS_JSON}" "${SOFT_BUDGET_CAP_USD}")" || {
    echo "Refusing launch: guarded_spend_usd=${CAP_CHECK} >= soft cap \$${SOFT_BUDGET_CAP_USD} (pass --override-soft-cap after user approval)" >&2
    exit 1
  }
  echo "Soft cap OK: guarded_spend_usd=\$${CAP_CHECK} < \$${SOFT_BUDGET_CAP_USD}"
fi

# 2. Check live VMs against global CPUS_ALL_REGIONS=32 cap (g2-* uses GPU quota, not CPUS_ALL_REGIONS).
LIVE_VMS="$(gcloud_cmd compute instances list --filter='status=RUNNING OR status=STAGING' --format='value(name,zone,machineType.basename())')"
USED_VCPUS="$(printf '%s\n' "${LIVE_VMS}" | awk 'NF>=3 && $3 !~ /^g2-/ {n=split($3,a,"-"); if (a[n] ~ /^[0-9]+$/) s+=a[n]} END {print s+0}')"
if (( USED_VCPUS + REQ_VCPUS > 32 )); then
  echo "Global CPUS_ALL_REGIONS=32 exceeded: used=${USED_VCPUS} + req=${REQ_VCPUS} > 32" >&2
  echo "${LIVE_VMS}" >&2
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "DRY_RUN: would wait until CPUS_ALL_REGIONS headroom >= ${REQ_VCPUS} before launching ${VM_NAME} (${MACHINE_TYPE}, ${LOCAL_SSDS}x375G NVMe)."
    exit 0
  fi
  echo "Aborting: wait for running VM(s) to finish before launching ${VM_NAME} (${MACHINE_TYPE})." >&2
  exit 1
fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "DRY_RUN OK: verified baseline SHAs (${LOCAL_B_SHA:0:12}/${LOCAL_G_SHA:0:12}), vCPUs ${USED_VCPUS}+${REQ_VCPUS}<=32."
  echo "Would create ${VM_NAME} (${MACHINE_TYPE}, ${LOCAL_SSDS}x375G NVMe RAID0, SPOT, 24h DELETE) in ${ZONES[*]}."
  exit 0
fi

# 3. Create Spot VM with requested local NVMe SSD count.
LOCAL_SSD_ARGS=()
for _ in $(seq 1 "${LOCAL_SSDS}"); do
  LOCAL_SSD_ARGS+=(--local-ssd=interface=NVME)
done
CHOSEN_ZONE=""
for ZONE in "${ZONES[@]}"; do
  echo "Attempting to create ${VM_NAME} (${MACHINE_TYPE}, ${LOCAL_SSDS}x375G NVMe) in ${ZONE}..."
  if gcloud_cmd compute instances create "${VM_NAME}" \
      --zone="${ZONE}" \
      --machine-type="${MACHINE_TYPE}" \
      --image-family=ubuntu-2404-lts-amd64 \
      --image-project=ubuntu-os-cloud \
      --boot-disk-size=100GB \
      --boot-disk-type=pd-balanced \
      --boot-disk-auto-delete \
      "${LOCAL_SSD_ARGS[@]}" \
      --provisioning-model=SPOT \
      --max-run-duration=24h \
      --instance-termination-action=DELETE \
      --maintenance-policy=TERMINATE \
      --labels=datacloud=antigravity,study=clinical-v2,tier=wgs-markdup-std \
      --metadata-from-file="ssh-keys=${SSH_META}" \
      --format=json > "${SCRATCH_DIR}/gcp_wgs_std_create_raw.json"; then
    CHOSEN_ZONE="${ZONE}"
    break
  fi
  echo "Zone ${ZONE} failed; trying next fallback..." >&2
done

[[ -n "${CHOSEN_ZONE}" ]] || { echo "Failed to create ${VM_NAME} in any zone: ${ZONES[*]}" >&2; exit 1; }

# 4. Run zero-spend guard immediately to verify SPOT + maxRunDuration compliance.
"${CACHE_PY}" "${GUARD_PY}"

VM_IP="$(gcloud_cmd compute instances describe "${VM_NAME}" --zone="${CHOSEN_ZONE}" --format='value(networkInterfaces[0].accessConfigs[0].natIP)')"
[[ -n "${VM_IP}" ]] || { echo "Could not resolve external IP for ${VM_NAME}" >&2; exit 1; }
echo "Created ${VM_NAME} in ${CHOSEN_ZONE} at ${VM_IP}"
ssh-keygen -f "${HOME}/.ssh/known_hosts" -R "${VM_IP}" >/dev/null 2>&1 || true

SSH_OPTS=(-i "${SSH_KEY}" -o StrictHostKeyChecking=accept-new -o ConnectTimeout=15)
for attempt in $(seq 1 20); do
  if ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "true" 2>/dev/null; then
    break
  fi
  echo "Waiting for SSH (${attempt}/20)..."
  sleep 5
done

# 5. Prepare 4x375G NVMe RAID0 /scratch, tmpfs rclone dir, and base OS packages.
ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" 'bash -s' <<'REMOTE_PREP'
set -euo pipefail
# Disable unattended-upgrades before apt-get so background upgrades do not race apt or reboot
sudo systemctl disable --now unattended-upgrades apt-daily.timer apt-daily-upgrade.timer 2>/dev/null || true

sudo apt-get update -qq
sudo apt-get install -y -qq mdadm curl jq pigz aria2 unzip bzip2 ca-certificates rsync

# Discover unmounted non-boot local NVMe SSDs for RAID0 /scratch
mapfile -t NVME_DEVS < <(for d in /dev/disk/by-id/google-local-nvme-ssd-*; do [[ -e "$d" ]] && readlink -f "$d"; done | sort -u)
if [[ "${#NVME_DEVS[@]}" -lt 2 ]]; then
  echo "Expected >=2 local NVMe SSDs, found: ${NVME_DEVS[*]}" >&2
  exit 1
fi
if ! mountpoint -q /scratch; then
  sudo mdadm --create --verbose /dev/md0 --level=0 --raid-devices="${#NVME_DEVS[@]}" "${NVME_DEVS[@]}" --force
  sudo mkfs.ext4 -F /dev/md0
  sudo mkdir -p /scratch
  sudo mount /dev/md0 /scratch
  sudo chown ubuntu:ubuntu /scratch
fi

# Bind-mount /scratch onto /mnt/media_backups to satisfy validate_media_backups_path() strictly
sudo mkdir -p /mnt/media_backups
if ! mountpoint -q /mnt/media_backups; then
  sudo mount --bind /scratch /mnt/media_backups
fi
sudo chown ubuntu:ubuntu /mnt/media_backups

# Strictly tmpfs for rclone.conf (never persisted to disk)
sudo mkdir -p /run/vardictrust-rclone
if ! mountpoint -q /run/vardictrust-rclone; then
  sudo mount -t tmpfs -o size=16m,mode=0700 tmpfs /run/vardictrust-rclone
fi
sudo chown ubuntu:ubuntu /run/vardictrust-rclone
sudo chmod 0700 /run/vardictrust-rclone

mkdir -p /scratch/vt_bin /scratch/vt_repo/benchmarks/clinical-v2-study /scratch/vt_repo/harness /scratch/vt_worker /scratch/wgs_work \
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/logs \
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/cargo-target/release \
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/perf_budget_issue185 \
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/static/ref \
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/static/truth

# Install micromamba -> /scratch/conda with samtools 1.24, bcftools, rtg-tools, rclone, pysam stack, python 3.12
if [[ ! -x /scratch/conda/bin/samtools ]]; then
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C /scratch bin/micromamba
  /scratch/bin/micromamba create -y -p /scratch/conda -c conda-forge -c bioconda \
    samtools=1.24 bcftools rtg-tools rclone python=3.12 pigz pysam numpy scipy pyyaml \
    pyarrow duckdb scikit-learn statsmodels pillow matplotlib
fi
/scratch/conda/bin/samtools --version | head -n 2

# Install isolated SoC + conveyor aligner tools -> /scratch/conda-soc (never disturbs /scratch/conda)
if [[ ! -x /scratch/conda-soc/bin/gatk ]]; then
  /scratch/bin/micromamba create -y -p /scratch/conda-soc -c conda-forge -c bioconda \
    python=3.10 gatk4 lofreq filt3r msisensor-pro ont-modkit bwa sra-tools hisat2
fi
mkdir -p /scratch/vt_bin
for tool in gatk lofreq filt3r msisensor-pro modkit bwa fasterq-dump sam-dump hisat2; do
  cat > "/scratch/vt_bin/${tool}" <<WRAP
#!/usr/bin/env bash
export PATH="/scratch/conda-soc/bin:\${PATH}"
exec "/scratch/conda-soc/bin/${tool}" "\$@"
WRAP
  chmod +x "/scratch/vt_bin/${tool}"
done
/scratch/vt_bin/gatk --version | tail -n 2
REMOTE_PREP

# 6. Upload sanitized rclone.conf strictly to tmpfs, worker script, locked baseline binaries, and study code.
TMP_RCLONE_CONF="$(mktemp -t vt_rclone_XXXXXX.conf)"
chmod 0600 "${TMP_RCLONE_CONF}"
trap 'rm -f "${TMP_RCLONE_CONF}"' EXIT
python3 - "${RCLONE_CONF}" "${TMP_RCLONE_CONF}" <<'PYEOF'
import sys
src, dst = sys.argv[1], sys.argv[2]
out, skip = [], False
with open(src, "r", encoding="utf-8") as fh:
    for line in fh:
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            skip = (s == "[gcs_stage]")
        if not skip:
            out.append(line)
with open(dst, "w", encoding="utf-8") as fh:
    fh.write("".join(out).rstrip("\n") + "\n")
PYEOF
scp "${SSH_OPTS[@]}" "${TMP_RCLONE_CONF}" "ubuntu@${VM_IP}:/run/vardictrust-rclone/rclone.conf"
rm -f "${TMP_RCLONE_CONF}"
if [[ -f "${GCS_SA_KEY}" ]]; then
  scp "${SSH_OPTS[@]}" "${GCS_SA_KEY}" "ubuntu@${VM_IP}:/run/vardictrust-rclone/gcs_stage_sa.json"
  ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "chmod 0600 /run/vardictrust-rclone/gcs_stage_sa.json && printf '\n[gcs_stage]\ntype = google cloud storage\nservice_account_file = /run/vardictrust-rclone/gcs_stage_sa.json\nbucket_policy_only = true\nlocation = us-west1\nstorage_class = STANDARD\n' >> /run/vardictrust-rclone/rclone.conf && chmod 0600 /run/vardictrust-rclone/rclone.conf"
fi
if [[ -n "${PEER_GPU_IP}" ]]; then
  scp "${SSH_OPTS[@]}" "${SSH_KEY}" "ubuntu@${VM_IP}:/run/vardictrust-rclone/peer_ed25519"
  ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "chmod 0600 /run/vardictrust-rclone/rclone.conf /run/vardictrust-rclone/peer_ed25519 && ls -la /run/vardictrust-rclone/"
else
  ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "chmod 0600 /run/vardictrust-rclone/rclone.conf && ls -la /run/vardictrust-rclone/rclone.conf"
fi

scp "${SSH_OPTS[@]}" "${WORKER_PY}" "ubuntu@${VM_IP}:/scratch/vt_worker/gcp_wgs_std_worker.py"
scp "${SSH_OPTS[@]}" "${BASELINE_BIN}" "ubuntu@${VM_IP}:/scratch/vt_bin/vardictrust"
scp "${SSH_OPTS[@]}" "${GATE_G_BIN}" "ubuntu@${VM_IP}:/mnt/media_backups/vardictrust-clinical-v2-study-cache/cargo-target/release/vardictrust-gate-g"
scp "${SSH_OPTS[@]}" "${STUDY_CACHE_DIR}/logs/gate_g_locked.json" "ubuntu@${VM_IP}:/mnt/media_backups/vardictrust-clinical-v2-study-cache/logs/gate_g_locked.json"
scp "${SSH_OPTS[@]}" "${STUDY_CACHE_DIR}/perf_budget_issue185/perf_budget_result.json" "ubuntu@${VM_IP}:/mnt/media_backups/vardictrust-clinical-v2-study-cache/perf_budget_issue185/perf_budget_result.json"

tar -C "${STUDY_SUBDIR}" --exclude='__pycache__' --exclude='.pytest_cache' -cf - . \
  | ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "tar -C /scratch/vt_repo/benchmarks/clinical-v2-study -xf - && ln -sfn /scratch/vt_repo/benchmarks/clinical-v2-study /scratch/vt_study"
tar -C "${STUDY_REPO_DIR}/harness" --exclude='__pycache__' --exclude='tests' -cf - . \
  | ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "tar -C /scratch/vt_repo/harness -xf -"

# 7. Verify remote binary SHAs, samtools 1.24 use_tok=0 support, pull small refs/truth from Drive, launch worker.
EXTRA_ARGS=""
if [[ -n "${DATASETS_ARG}" ]]; then
  EXTRA_ARGS+=" --datasets ${DATASETS_ARG}"
fi
if [[ "${INCLUDE_HYBRID_P1_P2}" -eq 1 ]]; then
  EXTRA_ARGS+=" --include-hybrid-p1-p2"
fi
if [[ "${UPLOAD_HIGH_DUP_CRAMS}" -eq 1 ]]; then
  EXTRA_ARGS+=" --upload-high-dup-crams"
fi
if [[ "${UPLOAD_MARKDUP_GCS}" -eq 1 && -f "${GCS_SA_KEY}" ]]; then
  EXTRA_ARGS+=" --upload-markdup-gcs"
fi
if [[ "${SELECTIVE_ARM_A}" -eq 1 ]]; then
  EXTRA_ARGS+=" --selective-arm-a"
fi
if [[ "${RESUME_FROM_GCS}" -eq 1 ]]; then
  EXTRA_ARGS+=" --resume-from-gcs"
fi
if [[ -n "${PEER_GPU_IP}" ]]; then
  EXTRA_ARGS+=" --peer-gpu-ip ${PEER_GPU_IP}"
fi

if [[ "${PULL_BWA_INDEXES}" -eq 1 || "${DATASETS_ARG}" =~ (C14-D4|HPC-5|P1_P2_TIER3_SRA_CLOUD|P1_P2_TIER3_GCS|P1_P2_ALL) ]]; then
  PULL_BWA_INDEXES=1
fi
ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "EXPECTED_B='${EXPECTED_BASELINE_SHA}' EXPECTED_G='${EXPECTED_GATE_G_SHA}' EXTRA_ARGS='${EXTRA_ARGS}' PULL_BWA_INDEXES='${PULL_BWA_INDEXES}' bash -s" <<'REMOTE_START'
set -euo pipefail
chmod +x /scratch/vt_bin/vardictrust /mnt/media_backups/vardictrust-clinical-v2-study-cache/cargo-target/release/vardictrust-gate-g
B_SHA="$(sha256sum /scratch/vt_bin/vardictrust | awk '{print $1}')"
G_SHA="$(sha256sum /mnt/media_backups/vardictrust-clinical-v2-study-cache/cargo-target/release/vardictrust-gate-g | awk '{print $1}')"
[[ "${B_SHA}" == "${EXPECTED_B}" ]] || { echo "Remote baseline sha mismatch: ${B_SHA}" >&2; exit 1; }
[[ "${G_SHA}" == "${EXPECTED_G}" ]] || { echo "Remote gate-g sha mismatch: ${G_SHA}" >&2; exit 1; }

# Verify compute-pod Python imports before launching worker
/scratch/conda/bin/python -c "import sys; sys.path.insert(0, '/scratch/vt_study'); import pysam, lib.oci_colocated_orchestrator; print('IMPORTS_OK')"

# Verify samtools 1.24 supports CRAM 3.1 + use_tok=0
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\nr1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n' > /scratch/wgs_work/tok_test.sam
printf '>chr1\nACGT\n' > /scratch/wgs_work/tok_test.fa
/scratch/conda/bin/samtools faidx /scratch/wgs_work/tok_test.fa
/scratch/conda/bin/samtools view -T /scratch/wgs_work/tok_test.fa -O cram,version=3.1,use_tok=0 -o /scratch/wgs_work/tok_test.cram /scratch/wgs_work/tok_test.sam
/scratch/conda/bin/samtools quickcheck /scratch/wgs_work/tok_test.cram
rm -f /scratch/wgs_work/tok_test.*

# Pull only needed refs (include BWA indexes when requested for SRA cloud alignment) and static truth from Google Drive inside GCP
RC="/scratch/conda/bin/rclone --config /run/vardictrust-rclone/rclone.conf"
if [[ "${PULL_BWA_INDEXES}" -eq 1 ]]; then
  ${RC} copy --transfers=8 \
    --filter='+ GRCh38.d1.vd1.**' --filter='+ GRCh38_GIABv3.**' --filter='- *' \
    "vardictrust_gdrive:clinical-v2-study/prestage/static/ref" "/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/static/ref"
else
  ${RC} copy --transfers=8 \
    --filter='- *.amb' --filter='- *.ann' --filter='- *.bwt' --filter='- *.pac' --filter='- *.sa' \
    --filter='+ GRCh38.d1.vd1.**' --filter='+ GRCh38_GIABv3.**' --filter='- *' \
    "vardictrust_gdrive:clinical-v2-study/prestage/static/ref" "/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/static/ref"
fi
${RC} copy --transfers=8 \
  "vardictrust_gdrive:clinical-v2-study/prestage/static/truth" "/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/static/truth"

# Launch detached worker
nohup /scratch/conda/bin/python /scratch/vt_worker/gcp_wgs_std_worker.py ${EXTRA_ARGS} \
  > /mnt/media_backups/vardictrust-clinical-v2-study-cache/logs/gcp_wgs_std.stdout.log 2>&1 < /dev/null &
echo "Launched gcp_wgs_std_worker.py PID=$!"
REMOTE_START

echo "DONE launching ${VM_NAME} (${CHOSEN_ZONE}, ${VM_IP})."
