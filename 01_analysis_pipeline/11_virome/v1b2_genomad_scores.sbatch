#!/bin/bash
#SBATCH --job-name=v15_v1b2_gmdsc
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=1-9
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%A_%a.out
# geNomad end-to-end (a2_genomad.sh recipe, --enable-score-calibration) re-run to keep the per-contig
# aggregated (and calibrated) virus/plasmid/chromosome scores, which a2/v1a did not persist. Asserts the virus id list
# reproduces the ids used before (CEMG: published viral_id; RF: v1a output).
# usage: sbatch --job-name=v1b2_gmdsc_ARM v1b2_genomad_scores.sbatch RF|CEMG
set -euo pipefail
ARM=$1
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
COW=C${SLURM_ARRAY_TASK_ID}
if [ "$ARM" = RF ]; then IN=$R/out/v1_rf_genomad/$COW/${COW}_min1500.fasta; REF=$R/out/v1_rf_genomad/$COW/genomad_ids.txt
elif [ "$ARM" = CEMG ]; then IN=$WORK/filtered/${COW}_min1500.fasta; REF=$CEMG/virome_cemg/viral_id/$COW/genomad_ids.txt
else echo "FATAL arm $ARM"; exit 1; fi
OUTDIR=$R/out/v1b2_genomad_scores_$ARM/$COW; mkdir -p "$OUTDIR"
[ -s "$IN" ] && [ -s "$REF" ] || { echo "FATAL missing input"; exit 1; }
W=$SLURM_TMPDIR/$COW; mkdir -p "$W"
( set +u; source $ENVS/env_genomad/bin/activate; set -u
  echo "genomad_version: $(genomad --version 2>&1); DB $(cat $GENOMAD_DB/version.txt)"
  genomad end-to-end --cleanup --enable-score-calibration --threads $SLURM_CPUS_PER_TASK "$IN" "$W/g" "$GENOMAD_DB" > "$OUTDIR/genomad.log" 2>&1 )
P=$(basename "$IN" .fasta)
find "$W/g" -name '*aggregated_classification.tsv' -o -name '*_compositions.tsv' -o -name '*_calibrated_aggregated_classification.tsv' | sort > $SLURM_TMPDIR/keep.txt
cat $SLURM_TMPDIR/keep.txt
[ -s $SLURM_TMPDIR/keep.txt ] || { echo "FATAL no aggregated classification"; exit 1; }
xargs -I{} cp {} "$OUTDIR/" < $SLURM_TMPDIR/keep.txt
cp "$W/g/${P}_summary/${P}_virus_summary.tsv" "$OUTDIR/genomad_virus_summary.tsv"
awk -F'\t' 'NR>1{print $1}' "$OUTDIR/genomad_virus_summary.tsv" | sed -E 's/\|provirus.*$//' | sort -u > "$OUTDIR/genomad_ids.txt"
if cmp -s "$OUTDIR/genomad_ids.txt" <(sort -u "$REF"); then echo "CONTROL $ARM $COW genomad_ids IDENTICAL to V1 input (n=$(wc -l < $REF))"
else echo "CONTROL $ARM $COW genomad_ids DIFFER new=$(wc -l < $OUTDIR/genomad_ids.txt) ref=$(wc -l < $REF) common=$(comm -12 $OUTDIR/genomad_ids.txt <(sort -u $REF) | wc -l)"; fi
touch "$OUTDIR/.done"; echo DONE_OK
