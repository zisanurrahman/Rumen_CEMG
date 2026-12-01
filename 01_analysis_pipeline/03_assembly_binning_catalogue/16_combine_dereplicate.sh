#!/bin/bash
# =============================================================================
# 16_combine_dereplicate.sh - Rumen CEMG 2026 (step 3: combined re-dereplicate)
# -----------------------------------------------------------------------------
# Pool CEMG tagged bins (827) + RF tagged bins, filter to MQ floor via genomeInfo,
# and dRep dereplicate the COMBINED set -> final species representatives.
# Params identical to the CEMG-only dereplicate: -pa0.93 -sa0.95 -nc0.50
# -comp50 -con10, fastANI, contamination-weighted (1/5/1).
#
# Usage:  sbatch --job-name=combine_derep 16_combine_dereplicate.sh
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=${PROJECT_DIR}/logs/combine_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/combine_%x_%j.err

set -euo pipefail
source "${PROJECT_DIR}/scripts/00_setup_paths.sh"

THREADS="${SLURM_CPUS_PER_TASK:-32}"
CEMG_BINS="${CATALOG}/tagged_bins"; CEMG_GINFO="${CATALOG}/genomeInfo.csv"
RF_BINS="${CATALOG}/rf_tagged_bins"; RF_GINFO="${CATALOG}/rf_genomeInfo.csv"
WORK="${CATALOG}/drep_combined"; REPS="${CATALOG}/representatives_final"
GLIST="${CATALOG}/drep_combined_genomes.txt"; GINFO="${CATALOG}/combined_genomeInfo.csv"

echo "=== step 3: combined re-dereplicate (CEMG + RF) ==="; echo "Started: $(date)"
ensure_apptainer
for f in "${CEMG_GINFO}" "${RF_GINFO}"; do [[ -f "$f" ]] || die "missing genomeInfo: $f"; done

# combined genome paths (CEMG + RF tagged bins)
ls "${CEMG_BINS}"/*.fa  > "${GLIST}"
ls "${RF_BINS}"/*.fa   >> "${GLIST}"
NCEMG=$(ls "${CEMG_BINS}"/*.fa | wc -l); NRF=$(ls "${RF_BINS}"/*.fa | wc -l)
echo "input bins: CEMG=${NCEMG} + RF=${NRF} = $(wc -l < "${GLIST}")"

# combined genomeInfo (single header)
{ echo "genome,completeness,contamination"; tail -n +2 "${CEMG_GINFO}"; tail -n +2 "${RF_GINFO}"; } > "${GINFO}"
echo "combined genomeInfo rows: $(($(wc -l < "${GINFO}")-1))"

container_preflight "${C_DREP}" "${CEMG_BINS}" "${RF_BINS}" "${GINFO}"
rm -rf "${WORK}"; mkdir -p "${WORK}"

echo "Running dRep dereplicate (combined)..."
app "${C_DREP}" dRep dereplicate "${WORK}" \
    -g "${GLIST}" --genomeInfo "${GINFO}" \
    -pa 0.93 -sa 0.95 -nc 0.50 -comp 50 -con 10 \
    --S_algorithm fastANI -comW 1 -conW 5 -strW 1 -p "${THREADS}"

DG="${WORK}/dereplicated_genomes"; [[ -d "${DG}" ]] || die "no dereplicated_genomes/"
rm -rf "${REPS}"; mkdir -p "${REPS}"; cp "${DG}"/*.fa "${REPS}/"
NREP=$(ls "${REPS}"/*.fa | wc -l)
NREP_CEMG=$(ls "${REPS}" | grep -c "_CEMG_"); NREP_RF=$(ls "${REPS}" | grep -c "_RF_")

echo ""; echo "=== COMBINED DEREPLICATE REPORT ==="
echo "final representatives: ${NREP}   (CEMG-derived=${NREP_CEMG}, RF-derived=${NREP_RF})"
echo "prior CEMG-only reps : 367   ->   delta: $((NREP-367))"
echo "per-cow (final reps):"; ls "${REPS}" | sed -E 's/_(CEMG|RF)_.*//' | sort | uniq -c | awk '{printf "  %s: %s\n",$2,$1}'
echo "Done: $(date)"
echo "$(date +%Y-%m-%d) step3 combined dereplicate: ${NREP} final reps (CEMG ${NREP_CEMG} + RF ${NREP_RF}) -> ${REPS}" >> "${PROJECT}/metadata/run_log.md"
