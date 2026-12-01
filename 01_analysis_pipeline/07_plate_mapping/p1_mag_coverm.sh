#!/bin/bash
#SBATCH --job-name=cemg_p1mag
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --array=1-107%40
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=1:30:00
#SBATCH --output=${PROJECT_DIR}/coauthor_rev_2026-08/logs/p1_%A_%a.log
# Per-plate read mapping of all 107 libraries (98 CEMG plates + 9 RF)
# to the 412-rep MAG catalogue. CoverM genome mode, minimap2-sr, >=95% read identity.
# Detection rule: covered_fraction >= 0.5.
# Uses the same CoverM which-shim and bind recipe as 11_virome/c1_abundance.sh.
set -uo pipefail
BASE=${PROJECT_DIR}
WORK=$BASE/coauthor_rev_2026-08
REPS=$BASE/results/catalog/representatives_final
META=$BASE/metadata/read_based_samples.tsv
SHIM=${WORK_DIR}/virome_cemg/bin
SIFC=${CONTAINER_DIR}/coverm_0.7.0.sif
TH=${SLURM_CPUS_PER_TASK:-16}
N=$SLURM_ARRAY_TASK_ID
ts(){ date "+%Y-%m-%d %H:%M:%S"; }

LINE=$(sed -n "${N}p" "$META")
TYPE=$(echo "$LINE" | cut -f1); SID=$(echo "$LINE" | cut -f2)
R1=$(echo "$LINE" | cut -f3);   R2=$(echo "$LINE" | cut -f4)
OUTDIR=$WORK/p1_mag_coverm; mkdir -p "$OUTDIR"
OUT=$OUTDIR/${SID}.tsv
[ -f "$OUTDIR/${SID}.done" ] && { echo "[$SID] already done"; exit 0; }
for f in "$R1" "$R2"; do [ -f "$f" ] || { echo "FATAL missing $f"; exit 1; }; done
[ -x "$SHIM/which" ] || { echo "FATAL missing which-shim"; exit 1; }
[ -f "$SIFC" ] || { echo "FATAL missing $SIFC"; exit 1; }

module load StdEnv/2023 2>/dev/null
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
# Fail early if apptainer cannot be resolved. `module load` alone is not enough: the module tree
# lives on CVMFS, so fall back to the CVMFS absolute path, then to a node-local install.
APPTAINER=$(command -v apptainer 2>/dev/null)
if [ -z "$APPTAINER" ]; then
  for cand in \
    apptainer \
    /opt/software/apptainer-1.1.8/bin/apptainer \
    /opt/software/apptainer-1.1/bin/apptainer; do
    [ -x "$cand" ] && { APPTAINER=$cand; break; }
  done
fi
[ -n "$APPTAINER" ] || { echo "FATAL: apptainer unavailable (module + all fallbacks) on $(hostname)"; exit 1; }
echo "using apptainer: $APPTAINER"
export APPTAINER_CACHEDIR=${WORK_DIR}/.apptainer_cache_coverm
export TMPDIR=$SLURM_TMPDIR
echo "[$(ts)] $SID ($TYPE) -> 412-rep catalogue (coverm genome, minimap2-sr, id>=0.95)"

"$APPTAINER" exec --bind "$SHIM/which:/usr/bin/which,/scratch,/lustre06,$SLURM_TMPDIR" \
  "$SIFC" \
  coverm genome \
    --coupled "$R1" "$R2" \
    --genome-fasta-directory "$REPS" \
    --genome-fasta-extension fa \
    -p minimap2-sr \
    --min-read-percent-identity 0.95 \
    --min-covered-fraction 0 \
    -m rpkm covered_fraction count length \
    --threads "$TH" \
    --output-file "$OUT.tmp" > "$OUTDIR/${SID}.coverm.log" 2>&1
RC=$?
echo "[$(ts)] $SID coverm exit=$RC"

# CoverM rpkm normalises to reads MAPPED TO THIS REFERENCE, not to the sequenced
# library. CEMG plates and RF recruit at very different rates,
# so record library size for renormalisation downstream.
count_reads(){ if [[ "$1" == *.gz ]]; then echo $(( $(zcat -f "$1" | wc -l) / 4 )); else echo $(( $(wc -l < "$1") / 4 )); fi; }
LIBSIZE=$(( $(count_reads "$R1") + $(count_reads "$R2") ))
echo "[$(ts)] $SID library size (R1+R2 reads): $LIBSIZE"

if [ $RC -eq 0 ] && [ -s "$OUT.tmp" ]; then
  mv "$OUT.tmp" "$OUT"
  printf '%s\t%s\t%s\n' "$SID" "$TYPE" "$LIBSIZE" > "$OUTDIR/${SID}.libsize"
  NROW=$(($(wc -l < "$OUT")-1))
  DET=$(awk -F'\t' 'NR>1 && $3>=0.5' "$OUT" | wc -l)
  echo "[$(ts)] $SID rows=$NROW detected(covfrac>=0.5)=$DET"
  touch "$OUTDIR/${SID}.done"
else
  echo "[$(ts)] $SID FAILED rc=$RC"; tail -25 "$OUTDIR/${SID}.coverm.log"; exit ${RC:-1}
fi
