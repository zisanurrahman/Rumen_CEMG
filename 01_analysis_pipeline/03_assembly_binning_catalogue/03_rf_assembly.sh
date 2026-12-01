#!/bin/bash
# Memory and walltime are set dynamically inside the script based on cow ID.
# Submit with explicit --mem and --time overrides; see usage notes below.
#
# Usage:
#   sbatch --mem=498G --time=24:00:00 --job-name=rf_C1 03_rf_assembly.sh C1   # C1/C2/C3
#   sbatch --mem=250G --time=18:00:00 --job-name=rf_C4 03_rf_assembly.sh C4   # C4-C9
#   sbatch --array=1-9 03_rf_assembly.sh                                        # array mode
#
# Memory tiers (based on RF input sizes):
#   C1, C2, C3 -> 498 GB, 24 h  (RF inputs ≥ 7 GB compressed)
#   C4-C9      -> 250 GB, 18 h
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=64
#SBATCH --output=${PROJECT_DIR}/logs/rf_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/rf_%x_%j.err

set -euo pipefail

# --- Paths ---
PROJECT=${PROJECT_DIR}
DEHOST_DIR=${PROJECT}/results/host_removed
ASM_OUT=${PROJECT}/results/assemblies/rf_per_cow

# --- Resolve cow ID ---
if [[ -n "${1:-}" ]]; then
    COW="$1"
elif [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    COW="C${SLURM_ARRAY_TASK_ID}"
else
    echo "ERROR: provide cow ID as \$1 or submit as a SLURM array" >&2
    exit 1
fi

# --- Validate cow ID ---
case "${COW}" in
    C1|C2|C3|C4|C5|C6|C7|C8|C9) : ;;
    *) echo "ERROR: unknown cow ID '${COW}'" >&2; exit 1 ;;
esac

# --- SPAdes memory cap: derive from the SLURM allocation so -m always matches
#     whatever --mem was requested at submit time (e.g. --mem=350G -> -m 350). ---
MEM_GB=$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null | grep -oP 'mem=\K[0-9]+(?=G)' | head -1)
[[ -z "${MEM_GB}" ]] && MEM_GB=$(( ${SLURM_MEM_PER_NODE:-358400} / 1024 ))

# --- Input files ---
IN_R1="${DEHOST_DIR}/${COW}/${COW}_dehosted_R1.fastq.gz"
IN_R2="${DEHOST_DIR}/${COW}/${COW}_dehosted_R2.fastq.gz"
OUT_DIR="${ASM_OUT}/${COW}"

# --- Dry-run mode ---
DRY_RUN=0
[[ "${2:-}" == "--dry-run" ]] && DRY_RUN=1

echo "=== RF assembly: ${COW} ==="
echo "Started  : $(date)"
echo "Host     : $(hostname)"
echo "Mem tier : ${MEM_GB} GB"
echo "Input R1 : ${IN_R1}"
echo "Input R2 : ${IN_R2}"
echo "Output   : ${OUT_DIR}"
[[ "$DRY_RUN" -eq 1 ]] && echo "=== DRY-RUN MODE ===" && exit 0

# --- Input validation ---
[[ -f "$IN_R1" ]] || { echo "ERROR: dehosted R1 not found: ${IN_R1}" >&2; exit 1; }
[[ -f "$IN_R2" ]] || { echo "ERROR: dehosted R2 not found: ${IN_R2}" >&2; exit 1; }

# --- Load SPAdes ---
module load StdEnv/2023 spades/4.2.0

mkdir -p "${OUT_DIR}"

echo "Launching metaSPAdes..."

spades.py --meta \
    -1 "${IN_R1}" \
    -2 "${IN_R2}" \
    -k 21,33,55,77,99 \
    -t 64 \
    -m "${MEM_GB}" \
    -o "${OUT_DIR}"

SPADES_EXIT=$?

if [[ "$SPADES_EXIT" -eq 0 ]]; then
    echo "Assembly finished: $(date)"
    echo "$(date +%Y-%m-%d) RF assembly ${COW}: SUCCESS, output at ${OUT_DIR}" \
        >> "${PROJECT}/metadata/run_log.md"
else
    echo "ERROR: SPAdes exited with code ${SPADES_EXIT}" >&2
    echo "$(date +%Y-%m-%d) RF assembly ${COW}: FAILED (exit ${SPADES_EXIT})" \
        >> "${PROJECT}/metadata/run_log.md"
    exit "${SPADES_EXIT}"
fi
