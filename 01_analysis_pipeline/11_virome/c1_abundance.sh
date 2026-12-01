#!/bin/bash
#SBATCH --job-name=vcemg_c1abund
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --array=1-107%20
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=8:00:00
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/c1_abund_%A_%a.log
# STAGE C - map each of the 107 per-sample read sets to the COMBINED vOTU catalogue with CoverM
# (minimap2-sr, >=90% read identity). RPKM + covered_fraction per vOTU. Detection = covfrac>=0.75.
# Includes a `which` shim for CoverM's BusyBox `which --tty-only` check.
set -uo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
export APPTAINER_CACHEDIR=${WORK_DIR}/.apptainer_cache_coverm
SIFC=$SIF/coverm_0.7.0.sif
SHIM=$WORK/bin
REF=$WORK/combined/combined_votu_catalogue.fasta
TH=${SLURM_CPUS_PER_TASK:-16}
N=$SLURM_ARRAY_TASK_ID
ts(){ date "+%Y-%m-%d %H:%M:%S"; }

LINE=$(sed -n "${N}p" "$META107")
TYPE=$(echo "$LINE" | cut -f1); SID=$(echo "$LINE" | cut -f2)
R1=$(echo "$LINE" | cut -f3);   R2=$(echo "$LINE" | cut -f4)
OUTDIR=$WORK/abundance/coverm; mkdir -p "$OUTDIR"
OUT=$OUTDIR/${SID}.tsv
[ -f "$OUTDIR/${SID}.done" ] && { echo "[$SID] already done"; exit 0; }
[ -f "$REF" ] || { echo "FATAL missing combined catalogue $REF"; exit 1; }
[ -f "$R1" ] || { echo "FATAL missing $R1"; exit 1; }
[ -f "$R2" ] || { echo "FATAL missing $R2"; exit 1; }
[ -x "$SHIM/which" ] || { echo "FATAL missing which-shim $SHIM/which"; exit 1; }
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
export TMPDIR=$SLURM_TMPDIR
echo "[$(ts)] $SID ($TYPE) mapping -> combined catalogue (coverm/minimap2-sr, id>=0.90)"
apptainer exec --bind "$SHIM/which:/usr/bin/which,/scratch,/lustre06,$SLURM_TMPDIR" \
  "$SIFC" \
  coverm contig \
    --coupled "$R1" "$R2" \
    --reference "$REF" \
    -p minimap2-sr \
    --min-read-percent-identity 0.90 \
    --min-covered-fraction 0 \
    -m rpkm covered_fraction count length \
    --threads "$TH" \
    --output-file "$OUT.tmp" > "$OUTDIR/${SID}.coverm.log" 2>&1
RC=$?
echo "[$(ts)] $SID coverm exit=$RC"
# CoverM's `rpkm` normalises to the reads mapped to this reference, not to the sequenced
# library. CEMG-plate and RF samples recruit at very different rates, so record the library
# size alongside; build_abundance107.py renormalises (it also keeps `count` and `length`).
count_reads(){ if [[ "$1" == *.gz ]]; then echo $(( $(zcat -f "$1" | wc -l) / 4 )); else echo $(( $(wc -l < "$1") / 4 )); fi; }
LIBSIZE=$(( $(count_reads "$R1") + $(count_reads "$R2") ))
echo "[$(ts)] $SID library size (R1+R2 reads): $LIBSIZE"

if [ $RC -eq 0 ] && [ -s "$OUT.tmp" ]; then
  mv "$OUT.tmp" "$OUT"
  printf '%s\t%s\n' "$SID" "$LIBSIZE" > "$OUTDIR/${SID}.libsize"
  NROW=$(($(wc -l < "$OUT")-1))
  DET=$(awk -F'\t' 'NR>1 && $3>=0.75' "$OUT" | wc -l)
  echo "[$(ts)] $SID rows=$NROW detected(cov>=0.75)=$DET"
  touch "$OUTDIR/${SID}.done"
else
  echo "[$(ts)] $SID FAILED rc=$RC; tail log:"; tail -25 "$OUTDIR/${SID}.coverm.log"; exit ${RC:-1}
fi
