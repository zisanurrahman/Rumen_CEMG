#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=30:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=350G
#SBATCH --output=${PROJECT_DIR}/logs/cemg_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/cemg_%x_%j.err

set -euo pipefail

# --- Paths ---
PROJECT=${PROJECT_DIR}
READS_DIR=${READS_DIR}
INTERMEDIATE=${WORK_DIR}/intermediate
ASM_OUT=${PROJECT}/results/assemblies/cemg_per_cow

# Optional suffix for parallel runs (e.g., export CEMG_OUTPUT_SUFFIX=_cpubase at sbatch time)
ASM_SUFFIX="${CEMG_OUTPUT_SUFFIX:-}"

# --- Resolve cow ID from $1 or SLURM array task ---
if [[ -n "${1:-}" ]]; then
    COW="$1"
elif [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    COW="C${SLURM_ARRAY_TASK_ID}"
else
    echo "ERROR: provide cow ID as \$1 (e.g. C1) or submit as a SLURM array" >&2
    exit 1
fi

# --- Dry-run mode: pass --dry-run as $2 to check file selection without running ---
DRY_RUN=0
[[ "${2:-}" == "--dry-run" ]] && DRY_RUN=1

echo "=== CEMG co-assembly: ${COW}${ASM_SUFFIX} ==="
echo "Started: $(date)"
echo "Host: $(hostname)"
[[ "$DRY_RUN" -eq 1 ]] && echo "=== DRY-RUN MODE: no data written ==="

# --- Collect input files, applying exclusions ---
# C5_FAA is excluded (tiny ~36 MB failed library); C5_FAA_b is kept.
R1_FILES=()
R2_FILES=()
EXCLUDED=()

for f in "${READS_DIR}/${COW}_"*"_QC_trimmed_R1.fastq.gz"; do
    [[ -e "$f" ]] || { echo "ERROR: glob matched nothing for ${COW} in ${READS_DIR}" >&2; exit 1; }
    base=$(basename "$f")

    # Drop C5_FAA (exact name match; C5_FAA_b has a different base so is unaffected)
    if [[ "$base" == "C5_FAA_QC_trimmed_R1.fastq.gz" ]]; then
        EXCLUDED+=("$base")
        continue
    fi

    r2="${f/_R1.fastq.gz/_R2.fastq.gz}"
    if [[ ! -e "$r2" ]]; then
        echo "ERROR: R2 missing for $f" >&2
        exit 1
    fi
    R1_FILES+=("$f")
    R2_FILES+=("$r2")
done

if [[ "${#R1_FILES[*]}" -eq 0 ]]; then
    echo "ERROR: no input files collected for ${COW}" >&2
    exit 1
fi

echo "Plates included : ${#R1_FILES[*]}"
if [[ "${#EXCLUDED[*]}" -gt 0 ]]; then
    echo "Excluded        : ${EXCLUDED[*]}"
fi
echo "R1 files:"
for f in ${R1_FILES[*]}; do printf "  %s\n" "$(basename "$f")"; done

if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "=== DRY-RUN complete. Exiting without running SPAdes. ==="
    exit 0
fi

# --- Resolve SPAdes memory from SLURM allocation ---
MEM_GB=$(scontrol show job "${SLURM_JOB_ID}" | grep -oP 'mem=\K[0-9]+(?=G)' | head -1)
if [[ -z "${MEM_GB}" ]]; then
    MEM_GB=$(( SLURM_MEM_PER_NODE / 1024 ))
fi
echo "SPAdes memory   : ${MEM_GB} GB (from SLURM allocation)"

# --- Load SPAdes ---
module load StdEnv/2023 spades/4.2.0

# --- Prepare directories ---
TMP_DIR="${INTERMEDIATE}/${COW}_cemg${ASM_SUFFIX}_$$"
mkdir -p "${TMP_DIR}" "${ASM_OUT}/${COW}${ASM_SUFFIX}"

POOLED_R1="${TMP_DIR}/${COW}_pooled_R1.fastq.gz"
POOLED_R2="${TMP_DIR}/${COW}_pooled_R2.fastq.gz"

# Pool reads - cat of gzip files produces valid multi-stream gzip
echo "Pooling ${#R1_FILES[*]} R1 files → ${POOLED_R1}"
cat ${R1_FILES[*]} > "${POOLED_R1}"

echo "Pooling ${#R2_FILES[*]} R2 files → ${POOLED_R2}"
cat ${R2_FILES[*]} > "${POOLED_R2}"

echo "Pooling complete. Launching metaSPAdes..."
echo "Output dir: ${ASM_OUT}/${COW}${ASM_SUFFIX}"

spades.py --meta \
    -1 "${POOLED_R1}" \
    -2 "${POOLED_R2}" \
    -k 21,33,55,77,99 \
    -t 64 \
    -m "${MEM_GB}" \
    -o "${ASM_OUT}/${COW}${ASM_SUFFIX}"

SPADES_EXIT=$?

if [[ "$SPADES_EXIT" -eq 0 ]]; then
    echo "Assembly finished successfully: $(date)"
    echo "Cleaning up pooled temp files..."
    rm -rf "${TMP_DIR}"
    echo "$(date +%Y-%m-%d) CEMG co-assembly ${COW}${ASM_SUFFIX}: SUCCESS, output at ${ASM_OUT}/${COW}${ASM_SUFFIX}" \
        >> "${PROJECT}/metadata/run_log.md"
else
    echo "ERROR: SPAdes exited with code ${SPADES_EXIT}" >&2
    echo "Temp files retained for inspection: ${TMP_DIR}" >&2
    echo "$(date +%Y-%m-%d) CEMG co-assembly ${COW}${ASM_SUFFIX}: FAILED (exit ${SPADES_EXIT}), temp at ${TMP_DIR}" \
        >> "${PROJECT}/metadata/run_log.md"
    exit "${SPADES_EXIT}"
fi
