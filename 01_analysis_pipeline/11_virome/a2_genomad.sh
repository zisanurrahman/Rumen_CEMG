#!/bin/bash
#SBATCH --job-name=vcemg_a2gmd
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=1-9
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/a2_genomad_%a.out
# STAGE A2 - geNomad end-to-end (PRIMARY viral caller) with score calibration, per cow.
# Persists viral contigs + summary + source-contig IDs.
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
COW=C${SLURM_ARRAY_TASK_ID}
IN=$WORK/filtered/${COW}_min1500.fasta
OUTDIR=$WORK/viral_id/$COW; mkdir -p "$OUTDIR"
[ -f "$OUTDIR/.genomad_done" ] && { echo "[$COW] genomad already done"; exit 0; }
[ -f "$IN" ] || { echo "FATAL missing $IN"; exit 1; }
NCPU=$SLURM_CPUS_PER_TASK
W=$SLURM_TMPDIR/$COW; mkdir -p "$W"
echo "[$COW] $(date) geNomad end-to-end --enable-score-calibration"
( set +u; source $ENVS/env_genomad/bin/activate; set -u
  genomad end-to-end --cleanup --enable-score-calibration --threads $NCPU \
    "$IN" "$W/g" "$GENOMAD_DB" > "$W/genomad.log" 2>&1 )
S=$W/g/${COW}_min1500_summary
cp "$S/${COW}_min1500_virus.fna" "$OUTDIR/genomad_virus.fna"
cp "$S/${COW}_min1500_virus_summary.tsv" "$OUTDIR/genomad_virus_summary.tsv"
# also persist full-contig aggregated classification (for taxonomy/plasmid context)
cp "$S/${COW}_min1500_virus_summary.tsv" "$OUTDIR/genomad_virus_summary.tsv"
awk -F'\t' 'NR>1{print $1}' "$OUTDIR/genomad_virus_summary.tsv" | sed -E 's/\|provirus.*$//' | sort -u > "$OUTDIR/genomad_ids.txt"
echo "[$COW] $(date) geNomad DONE virus_contigs=$(wc -l < "$OUTDIR/genomad_ids.txt")"
touch "$OUTDIR/.genomad_done"
