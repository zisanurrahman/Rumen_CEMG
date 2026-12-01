#!/bin/bash
#SBATCH --job-name=vcemg_e2iphop
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=16
#SBATCH --mem=249G
#SBATCH --time=2-00:00:00
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/e2_iphop_%A_%a.log
# STAGE E tier2 - iPHoP 1.4.2 host prediction on CEMG-only vOTU chunks vs bundled IMG/VR DB.
# mem=249G (WIsH memory-bound), out_dir on scratch (resumable). Array set by launcher.
set -u
source ${WORK_DIR}/virome_cemg/PATHS.env
SIFFILE=$SIF/iphop_1.4.2.sif
I=$SLURM_ARRAY_TASK_ID
CHUNK=$WORK/host/iphop/chunks/chunk_${I}.fasta
OUTDIR=$WORK/host/iphop/chunk_${I}
mkdir -p "$OUTDIR"
ts(){ date "+%Y-%m-%d %H:%M:%S"; }
[ -f "$OUTDIR/.done" ] && { echo "[chunk $I] done"; exit 0; }
[ -f "$CHUNK" ] || { echo "FATAL missing $CHUNK"; exit 1; }
DBDIR=$(find "$IPHOP_DB" -maxdepth 1 -mindepth 1 -type d -name '*_rw*' 2>/dev/null | head -1)
[ -z "$DBDIR" ] && DBDIR=$(find "$IPHOP_DB" -maxdepth 1 -mindepth 1 -type d ! -name '.*' 2>/dev/null | head -1)
[ -z "$DBDIR" ] && { echo "FATAL no iphop db subdir under $IPHOP_DB"; ls -la "$IPHOP_DB"; exit 1; }
echo "[$(ts)] DBDIR=$DBDIR chunk=$I ($(grep -c '^>' "$CHUNK") seqs)"
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
# out_dir on scratch (persistent/resumable), not $SLURM_TMPDIR
OD=$OUTDIR/out
apptainer exec --bind "$SLURM_TMPDIR,/scratch" "$SIFFILE" \
  iphop predict --fa_file "$CHUNK" --db_dir "$DBDIR" --out_dir "$OD" -t ${SLURM_CPUS_PER_TASK:-16} \
  > "$OUTDIR/iphop.log" 2>&1
RC=$?
echo "[$(ts)] iphop exit=$RC"
cp "$OD/Host_prediction_to_genus_m90.csv" "$OUTDIR/" 2>/dev/null
if [ -s "$OUTDIR/Host_prediction_to_genus_m90.csv" ]; then
  echo "[$(ts)] chunk $I predictions=$(($(wc -l < "$OUTDIR/Host_prediction_to_genus_m90.csv")-1))"
  touch "$OUTDIR/.done"
elif [ $RC -eq 0 ]; then
  touch "$OUTDIR/.done"; echo "[chunk $I] 0 predictions, done"
else
  echo "[chunk $I] FAILED rc=$RC"; tail -25 "$OUTDIR/iphop.log"; exit $RC
fi
