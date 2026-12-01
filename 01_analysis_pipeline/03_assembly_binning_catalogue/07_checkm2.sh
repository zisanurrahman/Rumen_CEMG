#!/bin/bash
# =============================================================================
# 07_checkm2.sh - Rumen CEMG 2026  (STEP 2: CheckM2 over all tagged bins)
# -----------------------------------------------------------------------------
# ONE CheckM2 run over all 827 TAGGED bins (names already carry C{n}_CEMG_ so the
# resulting genomeInfo.csv keys match what dRep will see). Emits:
#   - results/catalog/checkm2/quality_report.tsv   (full CheckM2 output)
#   - results/catalog/genomeInfo.csv               (genome,completeness,contamination)
# and back-fills completeness/contamination into manifest/bin_provenance.tsv.
#
# Container patterns: app() wrapper binds /project /scratch
# $SLURM_TMPDIR; preflight before the heavy DIAMOND phase; trap persists logs.
#
# Usage:  sbatch --job-name=checkm2 07_checkm2.sh
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --output=${PROJECT_DIR}/logs/checkm2_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/checkm2_%x_%j.err

set -euo pipefail
source "${PROJECT_DIR}/scripts/00_setup_paths.sh"

THREADS="${SLURM_CPUS_PER_TASK:-32}"
BINS_IN="${CATALOG}/tagged_bins"
OUT="${CATALOG}/checkm2"
GINFO="${CATALOG}/genomeInfo.csv"
BIN_MAN="${CATALOG}/manifest/bin_provenance.tsv"
STAGE="${SLURM_TMPDIR:-/tmp}/checkm2_$$"

cleanup(){
  mkdir -p "${OUT}/logs_partial"
  cp -f "${STAGE}"/*.log "${STAGE}"/checkm2.log "${OUT}/logs_partial/" 2>/dev/null || true
  rm -rf "${STAGE}" 2>/dev/null || true
}
trap cleanup EXIT

echo "=== STEP 2: CheckM2 (all tagged bins) ==="
echo "Started : $(date) | Host: $(hostname) | Threads: ${THREADS}"
ensure_apptainer
mkdir -p "${OUT}" "${STAGE}"

NBINS=$(ls "${BINS_IN}"/*.fa 2>/dev/null | wc -l)
echo "Input bins: ${NBINS} (expect 827)"
[[ "${NBINS}" -eq 827 ]] || echo "WARN: expected 827 tagged bins, found ${NBINS}"
[[ -f "${CHECKM2_DB}" ]] || die "CheckM2 DB not found: ${CHECKM2_DB}"

# Preflight: container must see bins dir + DB
container_preflight "${C_CHECKM2}" "${BINS_IN}" "${CHECKM2_DB}"

echo "Running CheckM2 predict..."
app "${C_CHECKM2}" checkm2 predict \
    --input "${BINS_IN}" \
    --extension .fa \
    --output-directory "${OUT}" \
    --database_path "${CHECKM2_DB}" \
    --tmpdir "${STAGE}" \
    --threads "${THREADS}" \
    --force

QR="${OUT}/quality_report.tsv"
[[ -f "${QR}" ]] || die "CheckM2 produced no quality_report.tsv"

# ---- genomeInfo.csv : genome,completeness,contamination ----------------------
# quality_report.tsv cols: Name  Completeness  Contamination  ...
echo "genome,completeness,contamination" > "${GINFO}"
awk -F'\t' 'NR==1{
      for(i=1;i<=NF;i++){if($i=="Name")n=i; if($i=="Completeness")c=i; if($i=="Contamination")k=i}
      next
    }
    n&&c&&k { print $n".fa" "," $c "," $k }' "${QR}" >> "${GINFO}"

NQ=$(($(wc -l < "${GINFO}")-1))
echo "genomeInfo rows: ${NQ}"

# ---- back-fill completeness/contamination into bin_provenance.tsv -------------
if [[ -f "${BIN_MAN}" ]]; then
  awk -F'\t' 'NR==FNR{
        if(FNR==1){for(i=1;i<=NF;i++){if($i=="Name")n=i;if($i=="Completeness")c=i;if($i=="Contamination")k=i}; next}
        comp[$n]=$c; cont[$n]=$k; next
      }
      BEGIN{OFS="\t"}
      FNR==1{print; next}
      { key=$1; if(key in comp){$5=comp[key]; $6=cont[key]} print }' \
      "${QR}" "${BIN_MAN}" > "${BIN_MAN}.tmp" && mv "${BIN_MAN}.tmp" "${BIN_MAN}"
  echo "bin_provenance.tsv quality back-filled"
fi

echo ""
echo "=== QUALITY SUMMARY ==="
awk -F',' 'NR>1{n++; if($2>=90&&$3<=5)hq++; else if($2>=50&&$3<=10)mq++}
     END{printf "total=%d  HQ(>=90/<=5)=%d  MQ(>=50/<=10,excl HQ)=%d  below-MQ=%d\n", n,hq,mq,n-hq-mq}' "${GINFO}"

echo "Done: $(date)"
echo "$(date +%Y-%m-%d) STEP2 CheckM2: ${NQ} bins scored, genomeInfo.csv + bin_provenance back-filled" >> "${PROJECT}/metadata/run_log.md"
