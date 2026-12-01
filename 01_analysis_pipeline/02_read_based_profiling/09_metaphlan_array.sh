#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --job-name=mpa_batch
#SBATCH --output=${PROJECT_DIR}/logs/%x_%A_%a.out
# ============================================================
# 09_metaphlan_array.sh - MetaPhlAn 4.1.0 batch over read_based_samples.tsv
# CEMG per-plate + RF per-cow. Idempotent (skips samples already profiled).
# Submit: sbatch --array=1-107%20 09_metaphlan_array.sh
# ============================================================
set -uo pipefail
PROJ=${PROJECT_DIR}
TOOLS=${TOOLS_DIR}
SIF="${TOOLS}/containers/metaphlan_4.1.0.sif"
MPA_DBDIR="${TOOLS}/databases/metaphlan_vJan25"
MPA_INDEX="mpa_vJan25_CHOCOPhlAnSGB_202503"
SHEET="${PROJ}/metadata/read_based_samples.tsv"
THREADS="${SLURM_CPUS_PER_TASK:-32}"
TIMEBIN=time

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SHEET")
TYPE=$(echo "$LINE" | cut -f1); SID=$(echo "$LINE" | cut -f2)
R1=$(echo "$LINE" | cut -f3); R2=$(echo "$LINE" | cut -f4)
[[ -n "$SID" ]] || { echo "no sample at line ${SLURM_ARRAY_TASK_ID}"; exit 1; }

OUT_DIR="${PROJ}/results/read_based/taxonomy/metaphlan/${SID}"
PROFILE="${OUT_DIR}/${SID}_metaphlan.txt"
if [[ -s "$PROFILE" ]] && grep -q "UNCLASSIFIED" "$PROFILE" 2>/dev/null; then
  echo "[$(date +%F_%T)] SKIP ${SID} — already profiled"; exit 0
fi
mkdir -p "$OUT_DIR"
TMP="${SLURM_TMPDIR:-/tmp}/mpa_${SID}"; mkdir -p "$TMP"
cleanup(){ cp -f "${TMP}/${SID}_metaphlan.txt" "${TMP}/${SID}.bowtie2.bz2" "${TMP}/${SID}_metaphlan.log" "$OUT_DIR/" 2>/dev/null || true; }
trap cleanup EXIT

module load apptainer 2>/dev/null
export APPTAINER_BINDPATH="${SLURM_TMPDIR:-/tmp},/scratch,/project"
echo "[$(date +%F_%T)] MetaPhlAn ${TYPE} ${SID}"
for f in "$R1" "$R2"; do [[ -s "$f" ]] || { echo "missing input $f"; exit 1; }; done

set +e
"${TIMEBIN}" -v apptainer exec "$SIF" metaphlan \
   "${R1},${R2}" --input_type fastq \
   --bowtie2db "$MPA_DBDIR" --index "$MPA_INDEX" \
   --bowtie2out "${TMP}/${SID}.bowtie2.bz2" --tmp_dir "$TMP" \
   --nproc "$THREADS" --sample_id "$SID" --unclassified_estimation \
   -t rel_ab_w_read_stats -o "${TMP}/${SID}_metaphlan.txt" 2> "${TMP}/${SID}_metaphlan.log"
rc=$?
set -e
tail -8 "${TMP}/${SID}_metaphlan.log"
[[ $rc -eq 0 && -s "${TMP}/${SID}_metaphlan.txt" ]] || { echo "FAILED ${SID} (exit $rc)"; exit ${rc:-1}; }
echo "[$(date +%F_%T)] DONE ${SID}"
