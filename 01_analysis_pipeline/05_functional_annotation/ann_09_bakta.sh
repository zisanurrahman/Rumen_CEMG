#!/bin/bash
#SBATCH --job-name=ann_bakta
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --output=${PROJECT_DIR}/results/annotation/logs/bakta_%A_%a.out
#SBATCH --error=${PROJECT_DIR}/results/annotation/logs/bakta_%A_%a.err
# Bakta 1.10.4 full DB - per-gene backbone (products/gene symbols/EC/locus tags
# + tRNA/rRNA for MIMAG). Resumable: per-genome .done marker; inode-safe: run in
# $SLURM_TMPDIR, copy only finals to /project. Array over the 412 reps.
set -euo pipefail
source "${PROJECT_DIR}/scripts/ann_setup.sh"
ensure_apptainer

resolve_genome "${SLURM_ARRAY_TASK_ID}"
OUT="${ANN}/bakta/${GID}"
MK="${MARKERS}/bakta.${GID}.done"
if [[ -f "${MK}" ]]; then echo "SKIP ${GID} (done)"; exit 0; fi

WORK="${SLURM_TMPDIR}/bakta_${GID}"
mkdir -p "${WORK}"
trap 'cp "${WORK}"/*.log "${ANN}/logs/" 2>/dev/null || true' EXIT

echo "[$(date '+%F %T')] bakta ${GID}"
container_preflight "${C_BAKTA}" "${FA}" "${BAKTA_DB}"

app "${C_BAKTA}" bakta \
    --db "${BAKTA_DB}" \
    --output "${WORK}" \
    --prefix "${GID}" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --translation-table 11 \
    --keep-contig-headers \
    --force \
    "${FA}"
rc=$?
[[ ${rc} -eq 0 ]] || die "bakta exit ${rc} for ${GID}"

# ---- copy finals to /project (few files/genome; inode-safe) ----
mkdir -p "${OUT}"
for ext in gff3 gbff faa fna ffn tsv txt json; do
  cp "${WORK}/${GID}.${ext}" "${OUT}/" 2>/dev/null || true
done
# sanity: the .faa (proteins) and .tsv (features) must be non-empty - they feed
# every downstream caller + the manifest.
[[ -s "${OUT}/${GID}.faa" ]] || die "empty/missing proteins ${OUT}/${GID}.faa"
[[ -s "${OUT}/${GID}.tsv" ]] || die "empty/missing features ${OUT}/${GID}.tsv"

touch "${MK}"
echo "[$(date '+%F %T')] DONE bakta ${GID}"
