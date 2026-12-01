#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=80G
#SBATCH --output=${PROJECT_DIR}/logs/dehost_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/dehost_%x_%j.err

set -euo pipefail

PROJECT=${PROJECT_DIR}
READS_DIR=${READS_DIR}
BOVINE_IDX=${DB_DIR}/bovine/bovine.mmi
PLANT_IDX=${DB_DIR}/plant_feed/plant_feed.mmi
DEHOST_OUT=${PROJECT}/results/host_removed

if [[ -n "${1:-}" ]]; then
    COW="$1"
elif [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    COW="C${SLURM_ARRAY_TASK_ID}"
else
    echo "ERROR: provide cow ID as \$1 or submit as a SLURM array" >&2
    exit 1
fi

case "${COW}" in
    C1) RF_PREFIX="RFS1_C1" ;;
    C2) RF_PREFIX="RFS1_C2" ;;
    C3) RF_PREFIX="RFS1_C3" ;;
    C4) RF_PREFIX="RFS1_C4" ;;
    C5) RF_PREFIX="RFS1_C5" ;;
    C6) RF_PREFIX="RFS2_C6" ;;
    C7) RF_PREFIX="RFS2_C7" ;;
    C8) RF_PREFIX="RFS2_C8" ;;
    C9) RF_PREFIX="RFS2_C9" ;;
    *)  echo "ERROR: unknown cow ID '${COW}'" >&2; exit 1 ;;
esac

R1="${READS_DIR}/${RF_PREFIX}_QC_trimmed_R1.fastq.gz"
R2="${READS_DIR}/${RF_PREFIX}_QC_trimmed_R2.fastq.gz"
OUT_DIR="${DEHOST_OUT}/${COW}"
OUT_R1="${OUT_DIR}/${COW}_dehosted_R1.fastq.gz"
OUT_R2="${OUT_DIR}/${COW}_dehosted_R2.fastq.gz"
STATS="${OUT_DIR}/host_removal_stats.txt"

# Count files go to /scratch - small, survive job end for debugging
TMP_DIR="${WORK_DIR}/intermediate/${COW}_dehost_$$"
# Uncompressed intermediate FASTQ goes to local NVMe SSD - auto-cleaned by SLURM
STAGE_TMPDIR="${SLURM_TMPDIR}/dehost_${COW}"
BOV_CLEAN_R1="${STAGE_TMPDIR}/bov_clean_R1.fastq"
BOV_CLEAN_R2="${STAGE_TMPDIR}/bov_clean_R2.fastq"

DRY_RUN=0
[[ "${2:-}" == "--dry-run" ]] && DRY_RUN=1

echo "=== RF host+plant removal: ${COW} ==="
echo "Started: $(date)"
echo "Host: $(hostname)"
echo "Input R1 : ${R1}"
echo "Input R2 : ${R2}"
echo "Output R1: ${OUT_R1}"
echo "Output R2: ${OUT_R2}"
echo "Bovine   : ${BOVINE_IDX}"
echo "Plant    : ${PLANT_IDX}"
[[ "$DRY_RUN" -eq 1 ]] && echo "=== DRY-RUN MODE ===" && exit 0

[[ -f "$R1" ]]         || { echo "ERROR: R1 not found: ${R1}" >&2; exit 1; }
[[ -f "$R2" ]]         || { echo "ERROR: R2 not found: ${R2}" >&2; exit 1; }
[[ -f "$BOVINE_IDX" ]] || { echo "ERROR: bovine index not found: ${BOVINE_IDX}" >&2; exit 1; }
[[ -f "$PLANT_IDX" ]]  || { echo "ERROR: plant index not found: ${PLANT_IDX}" >&2; exit 1; }

module load StdEnv/2023 minimap2/2.28 samtools/1.18

# Verify local SSD has room for uncompressed intermediate (~15 GB each side = ~30 GB)
AVAIL_GB=$(df -BG --output=avail "${SLURM_TMPDIR}" | tail -1 | tr -dc '0-9')
if [[ ${AVAIL_GB} -lt 50 ]]; then
    echo "ERROR: SLURM_TMPDIR has only ${AVAIL_GB}G free, need >= 50G" >&2
    exit 1
fi
echo "SLURM_TMPDIR: ${SLURM_TMPDIR} (${AVAIL_GB}G free)"

mkdir -p "${OUT_DIR}" "${TMP_DIR}" "${STAGE_TMPDIR}"

echo "Counting total input reads..."
TOTAL_READS=$(zcat "${R1}" | awk 'NR % 4 == 1' | wc -l)
echo "Total input pairs: ${TOTAL_READS}"

# Stage 1: Bovine removal.
# Intermediate written as uncompressed FASTQ to local NVMe SSD (SLURM_TMPDIR) -
# eliminates bgzf CPU overhead and Lustre small-block write bottleneck.
# samtools fastq -f 12 works on unsorted SAM: both reads in an unmapped pair
# independently carry flags 0x4 and 0x8, so no sort is needed.
echo ""
echo "Stage 1: Bovine removal (intermediate → local SSD, uncompressed)..."
minimap2 -ax sr -t 32 "${BOVINE_IDX}" "${R1}" "${R2}" 2>/dev/null \
  | tee >(samtools view -c -f 12 -F 256 > "${TMP_DIR}/bov_clean_count.txt") \
  | samtools fastq -f 12 -F 256 \
      -1 "${BOV_CLEAN_R1}" -2 "${BOV_CLEAN_R2}" \
      -0 /dev/null -s /dev/null -
wait
echo "Stage 1 complete: $(date)"

BOV_CLEAN_COUNT=$(cat "${TMP_DIR}/bov_clean_count.txt")
BOV_CLEAN_PAIRS=$(( BOV_CLEAN_COUNT / 2 ))
BOV_REMOVED=$(( TOTAL_READS - BOV_CLEAN_PAIRS ))
BOV_PCT=$(awk "BEGIN {printf \"%.4f\", ${BOV_REMOVED} / ${TOTAL_READS} * 100}")
echo "Bovine pairs removed: ${BOV_REMOVED} (${BOV_PCT}%)"

# Validate intermediate files before Stage 2
echo "BOV_CLEAN: $(ls -lh "${BOV_CLEAN_R1}" "${BOV_CLEAN_R2}" | awk '{print $NF, $5}')"
[[ -s "${BOV_CLEAN_R1}" ]] || { echo "ERROR: BOV_CLEAN_R1 is empty" >&2; exit 1; }
[[ -s "${BOV_CLEAN_R2}" ]] || { echo "ERROR: BOV_CLEAN_R2 is empty" >&2; exit 1; }

# Stage 2: Plant removal. Reads uncompressed from local SSD, writes gzip to /project.
# minimap2 stderr is not suppressed here - if it fails, we need to see why.
echo ""
echo "Stage 2: Plant removal..."
minimap2 -ax sr -t 32 --split-prefix "${STAGE_TMPDIR}/plant_split" "${PLANT_IDX}" "${BOV_CLEAN_R1}" "${BOV_CLEAN_R2}" \
  | tee >(samtools view -c -f 12 -F 256 > "${TMP_DIR}/plant_clean_count.txt") \
  | samtools fastq -f 12 -F 256 \
      -1 "${OUT_R1}" -2 "${OUT_R2}" \
      -0 /dev/null -s /dev/null -
wait
echo "Stage 2 complete: $(date)"

PLANT_CLEAN_COUNT=$(cat "${TMP_DIR}/plant_clean_count.txt")
FINAL_READS=$(( PLANT_CLEAN_COUNT / 2 ))
PLANT_REMOVED=$(( BOV_CLEAN_PAIRS - FINAL_READS ))
TOTAL_REMOVED=$(( TOTAL_READS - FINAL_READS ))
PLANT_PCT=$(awk "BEGIN {printf \"%.4f\", ${PLANT_REMOVED} / ${TOTAL_READS} * 100}")
TOTAL_PCT=$(awk "BEGIN {printf \"%.4f\", ${TOTAL_REMOVED} / ${TOTAL_READS} * 100}")
RETAINED_PCT=$(awk "BEGIN {printf \"%.2f\", ${FINAL_READS} / ${TOTAL_READS} * 100}")

{
    echo "Sample              : ${COW} (${RF_PREFIX})"
    echo "Date                : $(date)"
    echo "Bovine index        : ${BOVINE_IDX}"
    echo "Plant index         : ${PLANT_IDX}"
    echo "Total input pairs   : ${TOTAL_READS}"
    echo "Bovine pairs removed: ${BOV_REMOVED} (${BOV_PCT}%)"
    echo "Plant pairs removed : ${PLANT_REMOVED} (${PLANT_PCT}%)"
    echo "Total removed       : ${TOTAL_REMOVED} (${TOTAL_PCT}%)"
    echo "Retained pairs      : ${FINAL_READS} (${RETAINED_PCT}%)"
} | tee "${STATS}"

echo "Removing intermediates..."
rm -rf "${STAGE_TMPDIR}" "${TMP_DIR}"

echo "$(date +%Y-%m-%d) RF dehost ${COW} (${RF_PREFIX}): SUCCESS | bovine=${BOV_PCT}% plant=${PLANT_PCT}% retained=${RETAINED_PCT}% (${FINAL_READS} pairs) | exit 0" \
    >> "${PROJECT}/metadata/run_log.md"

echo "Done: $(date)"
