#!/usr/bin/env bash
set -euo pipefail

# Launch 16-vCPU L4 GPU Spot worker (vt-soc-gpu-split-1) for Split 16+16 wave in us-west1-b:
#   w17 ONT (if incomplete) -> w15 markdup'd C03-D4 ILMN (via internal VPC rsync, $0 egress)
#   -> w12-w14 COLO829 DeepSomatic.
# Enforces zero-out-of-pocket constraints ($0.00 card spend, $160 soft Phase-1 check-in cap):
#   - SPOT provisioning, max-run-duration=24h, instance-termination-action=DELETE, boot-disk-auto-delete
#   - G2 GPU quota preflight check (counts only active g2-* VMs, cap 16 g2 vCPUs; does not consume CPUS_ALL_REGIONS)
#   - Reattaches existing vt-soc-data-1 (500 GB pd-balanced) when free
#   - rclone.conf copied strictly into 0700 tmpfs (/run/vardictrust-rclone, 0600 ubuntu:ubuntu)
#   - Immediate gcp_zero_spend_guard.py verification after VM creation

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT="${GCP_PROJECT:?Set GCP_PROJECT}"
ACCOUNT="${GCP_ACCOUNT:?Set GCP_ACCOUNT}"
STUDY_CACHE_DIR="${STUDY_CACHE_DIR:-/mnt/media_backups/vardictrust-clinical-v2-study-cache}"
VM_NAME="vt-soc-gpu-split-1"
MACHINE_TYPE="g2-standard-16"
ZONE="us-west1-a"
ZONES=("us-west1-a" "us-west1-c" "us-west1-b" "us-central1-a")
DATA_DISK_NAME="vt-soc-data-1"
USE_DATA_DISK=0
SOFT_BUDGET_CAP_USD="160.0"
OVERRIDE_SOFT_CAP=0
WORKER_ARGS=""
DRY_RUN=0
GCLOUD_BIN="${GCLOUD_BIN:-$(command -v gcloud)}"

SCRATCH_DIR="${GCP_STATE_DIR:-${STUDY_CACHE_DIR}/logs}"
SSH_KEY="${SSH_KEY:-${STUDY_CACHE_DIR}/xdg_config/ssh/vm_ed25519}"
SSH_META="${SSH_META:-${STUDY_CACHE_DIR}/xdg_config/ssh/gcp_ssh_keys.txt}"
RCLONE_CONF="${RCLONE_CONF:-${STUDY_CACHE_DIR}/xdg_config/rclone/rclone.conf}"
GCS_SA_KEY="${GCS_SA_KEY:-${STUDY_CACHE_DIR}/xdg_config/gcp/vt_gcs_stage_sa.json}"
WORKER_PY="${SCRIPT_DIR}/gcp_unseen_soc_worker.py"
GUARD_PY="${SCRIPT_DIR}/gcp_zero_spend_guard.py"
GUARD_STATUS_JSON="${STUDY_CACHE_DIR}/logs/gcp_zero_spend_guard_status.json"
CACHE_PY="${CACHE_PY:-${STUDY_CACHE_DIR}/venv/bin/python}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --vm-name)
      VM_NAME="$2"
      shift 2
      ;;
    --zone)
      ZONES=("$2")
      shift 2
      ;;
    --zones)
      IFS=',' read -r -a ZONES <<< "$2"
      shift 2
      ;;
    --data-disk)
      DATA_DISK_NAME="$2"
      USE_DATA_DISK=1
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
    --worker-args)
      WORKER_ARGS="$2"
      shift 2
      ;;
    --no-data-disk)
      USE_DATA_DISK=0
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

export CLOUDSDK_METRICS_ENVIRONMENT="${CLOUDSDK_METRICS_ENVIRONMENT:+$CLOUDSDK_METRICS_ENVIRONMENT }datacloud.antigravity"
export CLOUDSDK_BILLING_QUOTA_PROJECT="${PROJECT}"

gcloud_cmd() {
  "${GCLOUD_BIN}" --account="${ACCOUNT}" --project="${PROJECT}" "$@"
}

for f in "${SSH_KEY}" "${SSH_META}" "${RCLONE_CONF}" "${WORKER_PY}" "${GUARD_PY}"; do
  [[ -f "${f}" ]] || { echo "Missing required file: ${f}" >&2; exit 1; }
done

if [[ -f "${STUDY_CACHE_DIR}/logs/gcp_emergency_halt.flag" ]]; then
  echo "Refusing launch: gcp_emergency_halt.flag is present" >&2
  exit 1
fi

# Soft Phase-1 check-in spend cap ($160 default).
if [[ -f "${GUARD_STATUS_JSON}" && "${OVERRIDE_SOFT_CAP}" -eq 0 ]]; then
  CAP_CHECK="$("${CACHE_PY}" -c '
import json, sys
d = json.load(open(sys.argv[1]))
spend = float(d.get("guarded_spend_usd", 0.0))
cap = float(sys.argv[2])
print(f"{spend:.2f}")
sys.exit(0 if spend < cap else 1)
' "${GUARD_STATUS_JSON}" "${SOFT_BUDGET_CAP_USD}")" || {
    echo "Refusing launch: guarded_spend_usd=${CAP_CHECK} >= soft cap \$${SOFT_BUDGET_CAP_USD}" >&2
    exit 1
  }
  echo "Soft cap OK: guarded_spend_usd=\$${CAP_CHECK} < \$${SOFT_BUDGET_CAP_USD}"
fi

# G2 GPU quota check (g2-standard-16 uses NVIDIA_L4_GPUS / g2 quota, not CPUS_ALL_REGIONS).
LIVE_VMS="$(gcloud_cmd compute instances list --filter='status=RUNNING OR status=STAGING' --format='value(name,zone,machineType.basename())')"
USED_G2_VCPUS="$(printf '%s\n' "${LIVE_VMS}" | awk 'NF>=3 && $3 ~ /^g2-/ {n=split($3,a,"-"); if (a[n] ~ /^[0-9]+$/) s+=a[n]} END {print s+0}')"
if (( USED_G2_VCPUS + 16 > 16 )); then
  echo "G2 GPU quota exceeded: used_g2=${USED_G2_VCPUS} + req=16 > 16" >&2
  echo "${LIVE_VMS}" >&2
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "DRY_RUN: would wait until G2 GPU vCPU headroom >= 16 before launching ${VM_NAME} (${MACHINE_TYPE}, 1x L4 GPU) in ${ZONE}."
    exit 0
  fi
  echo "Aborting: wait for running g2-* VM(s) to finish before launching ${VM_NAME}." >&2
  exit 1
fi

DISK_ARGS=()
DISK_DESC="no-data-disk, /scratch/media_backups bind"
if [[ "${USE_DATA_DISK}" -eq 1 ]]; then
  DISK_ZONE="${ZONES[0]}"
  DISK_USERS="$(gcloud_cmd compute disks describe "${DATA_DISK_NAME}" --zone="${DISK_ZONE}" --format='value(users[0].basename())' 2>/dev/null || true)"
  if [[ -n "${DISK_USERS}" ]]; then
    echo "Note: ${DATA_DISK_NAME} currently attached to ${DISK_USERS}" >&2
    if [[ "${DRY_RUN}" -eq 0 ]]; then
      echo "Aborting: detach ${DATA_DISK_NAME} before attaching to ${VM_NAME}." >&2
      exit 1
    fi
  fi
  DISK_ARGS=(--disk="name=${DATA_DISK_NAME},device-name=soc-data,mode=rw,auto-delete=no")
  DISK_DESC="${DATA_DISK_NAME} (${DISK_ZONE})"
fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "DRY_RUN OK: g2 vCPUs ${USED_G2_VCPUS}+16<=16. Would create ${VM_NAME} (${MACHINE_TYPE}, 1x nvidia-l4, 1x375G NVMe, ${DISK_DESC}, SPOT, 24h DELETE) in zones: ${ZONES[*]}."
  exit 0
fi

CHOSEN_ZONE=""
for ZONE in "${ZONES[@]}"; do
  echo "Attempting to create ${VM_NAME} (${MACHINE_TYPE}, 1x nvidia-l4, ${DISK_DESC}) in ${ZONE}..."
  if gcloud_cmd compute instances create "${VM_NAME}" \
      --zone="${ZONE}" \
      --machine-type="${MACHINE_TYPE}" \
      --accelerator=type=nvidia-l4,count=1 \
      --image-family=common-cu129-ubuntu-2404-nvidia-580 \
      --image-project=deeplearning-platform-release \
      --boot-disk-size=100GB \
      --boot-disk-type=pd-balanced \
      --boot-disk-auto-delete \
      --local-ssd=interface=NVME \
      "${DISK_ARGS[@]}" \
      --provisioning-model=SPOT \
      --max-run-duration=24h \
      --instance-termination-action=DELETE \
      --maintenance-policy=TERMINATE \
      --labels=datacloud=antigravity,study=clinical-v2,tier=tier1-soc-split \
      --metadata-from-file="ssh-keys=${SSH_META}" \
      --format=json > "${SCRATCH_DIR}/gcp_soc_gpu_split_create_raw.json"; then
    CHOSEN_ZONE="${ZONE}"
    break
  fi
  echo "Zone ${ZONE} failed; trying next L4 failover zone..." >&2
done

[[ -n "${CHOSEN_ZONE}" ]] || { echo "Failed to create ${VM_NAME} in any zone: ${ZONES[*]}" >&2; exit 1; }

"${CACHE_PY}" "${GUARD_PY}"

VM_IP="$(gcloud_cmd compute instances describe "${VM_NAME}" --zone="${CHOSEN_ZONE}" --format='value(networkInterfaces[0].accessConfigs[0].natIP)')"
INTERNAL_IP="$(gcloud_cmd compute instances describe "${VM_NAME}" --zone="${CHOSEN_ZONE}" --format='value(networkInterfaces[0].networkIP)')"
echo "Created ${VM_NAME} in ${CHOSEN_ZONE} ext=${VM_IP} internal=${INTERNAL_IP}"
ssh-keygen -f "${HOME}/.ssh/known_hosts" -R "${VM_IP}" >/dev/null 2>&1 || true

SSH_OPTS=(-i "${SSH_KEY}" -o StrictHostKeyChecking=accept-new -o ConnectTimeout=15)
for attempt in $(seq 1 20); do
  if ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "true" 2>/dev/null; then
    break
  fi
  echo "Waiting for SSH (${attempt}/20)..."
  sleep 5
done

ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "USE_DATA_DISK='${USE_DATA_DISK}' bash -s" <<'REMOTE_PREP'
set -euo pipefail
sudo mkdir -p /scratch /mnt/media_backups /run/vardictrust-rclone
if ! mountpoint -q /scratch; then
  SSD_DEV="$(readlink -f /dev/disk/by-id/google-local-nvme-ssd-0)"
  EXISTING_MP="$(findmnt -n -o TARGET --source "${SSD_DEV}" || true)"
  if [[ -n "${EXISTING_MP}" ]]; then
    sudo mount --bind "${EXISTING_MP}" /scratch
  else
    sudo blkid "${SSD_DEV}" >/dev/null 2>&1 || sudo mkfs.ext4 -F "${SSD_DEV}"
    sudo mount "${SSD_DEV}" /scratch
  fi
  sudo chown ubuntu:ubuntu /scratch
fi
if ! mountpoint -q /mnt/media_backups; then
  if [[ "${USE_DATA_DISK}" -eq 1 ]]; then
    DATA_DEV="/dev/disk/by-id/google-soc-data"
    sudo mount "${DATA_DEV}" /mnt/media_backups
  else
    sudo mkdir -p /scratch/media_backups
    sudo chown ubuntu:ubuntu /scratch/media_backups
    sudo mount --bind /scratch/media_backups /mnt/media_backups
  fi
  sudo chown ubuntu:ubuntu /mnt/media_backups
fi
if ! mountpoint -q /run/vardictrust-rclone; then
  sudo mount -t tmpfs -o size=16m,mode=0700 tmpfs /run/vardictrust-rclone
fi
sudo chown ubuntu:ubuntu /run/vardictrust-rclone
sudo chmod 0700 /run/vardictrust-rclone
mkdir -p /mnt/media_backups/logs /mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/pods/P7

# Disable unattended-upgrades before apt-get so kernel/NVIDIA driver versions stay aligned
sudo systemctl disable --now unattended-upgrades apt-daily.timer apt-daily-upgrade.timer 2>/dev/null || true

# Ensure required CLI tools + GPU driver + docker are present on the DLVM image
sudo apt-get update -qq
sudo apt-get install -y -qq samtools tabix bcftools rsync curl ca-certificates unzip docker.io
if ! command -v nvidia-ctk >/dev/null 2>&1; then
  curl -fsSL https://nvidia.github.io/libnvidia-container/gpgkey | sudo gpg --dearmor --yes -o /usr/share/keyrings/nvidia-container-toolkit-keyring.gpg
  curl -s -L https://nvidia.github.io/libnvidia-container/stable/deb/nvidia-container-toolkit.list \
    | sed 's#deb https://#deb [signed-by=/usr/share/keyrings/nvidia-container-toolkit-keyring.gpg] https://#g' \
    | sudo tee /etc/apt/sources.list.d/nvidia-container-toolkit.list >/dev/null
  sudo apt-get update -qq
  sudo apt-get install -y -qq nvidia-container-toolkit
fi
sudo nvidia-ctk runtime configure --runtime=docker
sudo nvidia-ctk config --set nvidia-container-cli.no-cgroups --in-place
sudo systemctl enable --now docker
sudo systemctl restart docker
if ! command -v rclone >/dev/null 2>&1; then
  curl -fsSL https://rclone.org/install.sh | sudo bash
fi
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader
rclone --version | head -n 1
samtools --version | head -n 1
tabix --version | head -n 1
bcftools --version | head -n 1
sudo docker info >/dev/null
echo "GPU_PREFLIGHT_OK"
REMOTE_PREP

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
if [[ -f "${GCS_SA_KEY}" && "${CHOSEN_ZONE}" == us-west1-* ]]; then
  scp "${SSH_OPTS[@]}" "${GCS_SA_KEY}" "ubuntu@${VM_IP}:/run/vardictrust-rclone/gcs_stage_sa.json"
  ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "chmod 0600 /run/vardictrust-rclone/gcs_stage_sa.json && printf '\n[gcs_stage]\ntype = google cloud storage\nservice_account_file = /run/vardictrust-rclone/gcs_stage_sa.json\nbucket_policy_only = true\nlocation = us-west1\nstorage_class = STANDARD\n' >> /run/vardictrust-rclone/rclone.conf && chmod 0600 /run/vardictrust-rclone/rclone.conf"
else
  echo "Skipping [gcs_stage] for zone ${CHOSEN_ZONE} (Drive-only fallback avoids cross-region GCS egress)."
  ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" "chmod 0600 /run/vardictrust-rclone/rclone.conf"
fi
scp "${SSH_OPTS[@]}" "${WORKER_PY}" "ubuntu@${VM_IP}:/mnt/media_backups/gcp_unseen_soc_worker.py"
if [[ -n "${WORKER_ARGS}" ]]; then
  ssh "${SSH_OPTS[@]}" "ubuntu@${VM_IP}" \
    "nohup python3 /mnt/media_backups/gcp_unseen_soc_worker.py ${WORKER_ARGS} > /mnt/media_backups/logs/gcp_soc_worker.log 2>&1 < /dev/null & PID=\$!; echo \${PID} > /mnt/media_backups/logs/gcp_soc_worker.pid; echo \"Launched gcp_unseen_soc_worker.py PID=\${PID}\""
  echo "Ready & running: ${VM_NAME} ext=${VM_IP} internal=${INTERNAL_IP}"
else
  echo "Ready: ${VM_NAME} ext=${VM_IP} internal=${INTERNAL_IP} (pass --peer-gpu-ip ${INTERNAL_IP} to launch_gcp_wgs_std.sh)"
  echo "Note: start gcp_unseen_soc_worker.py (deepsomatic-only or all) once target CRAMs are staged."
fi
