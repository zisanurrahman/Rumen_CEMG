#!/bin/bash
#SBATCH --job-name=v15_v1a_rfgmd
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=1-9
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/v1a_rf_genomad_%a.out
# Harmonised virome, step 1: RF assemblies through the CEMG geNomad recipe.
# Filter = a1_filter.sh (seqkit seq -m 1500, ID prefix; RF keeps the original RF-build prefix "C{n}_" so ids
# never contain _CEMG_); geNomad = a2_genomad.sh (same env, same DB, end-to-end --cleanup --enable-score-calibration).
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
module load seqkit/2.5.1
COW=C${SLURM_ARRAY_TASK_ID}
R=${PROJECT_DIR}/revision_2026-11-18
OUTDIR=$R/out/v1_rf_genomad/$COW; mkdir -p "$OUTDIR"
IN=$CEMG/results/assemblies/rf_per_cow/$COW/scaffolds.fasta
[ -f "$IN" ] || { echo "FATAL missing $IN"; exit 1; }
W=$SLURM_TMPDIR/$COW; mkdir -p "$W"
seqkit seq -m 1500 -j $SLURM_CPUS_PER_TASK "$IN" | seqkit replace -p '^' -r "${COW}_" -o "$W/${COW}_min1500.fasta"
pre=$(seqkit stats -T "$IN" | awk 'NR==2{print $4"\t"$5}')
post=$(seqkit stats -T "$W/${COW}_min1500.fasta" | awk 'NR==2{print $4"\t"$5}')
echo -e "${COW}\tPRE\t${pre}\tPOST\t${post}" > "$OUTDIR/${COW}.filter_stats"
cat "$OUTDIR/${COW}.filter_stats"
cp "$W/${COW}_min1500.fasta" "$OUTDIR/${COW}_min1500.fasta"
echo "GENOMAD_DB=$GENOMAD_DB version.txt=$(cat $GENOMAD_DB/version.txt)"
( set +u; source $ENVS/env_genomad/bin/activate; set -u
  echo "genomad_version: $(genomad --version 2>&1)"
  genomad end-to-end --cleanup --enable-score-calibration --threads $SLURM_CPUS_PER_TASK \
    "$W/${COW}_min1500.fasta" "$W/g" "$GENOMAD_DB" > "$W/genomad.log" 2>&1 )
S=$W/g/${COW}_min1500_summary
cp "$W/genomad.log" "$OUTDIR/genomad.log"
cp "$S/${COW}_min1500_virus.fna" "$OUTDIR/genomad_virus.fna"
cp "$S/${COW}_min1500_virus_summary.tsv" "$OUTDIR/genomad_virus_summary.tsv"
awk -F'\t' 'NR>1{print $1}' "$OUTDIR/genomad_virus_summary.tsv" | sed -E 's/\|provirus.*$//' | sort -u > "$OUTDIR/genomad_ids.txt"
echo "[$COW] $(date) geNomad DONE virus_contigs=$(wc -l < "$OUTDIR/genomad_ids.txt") virus_seqs=$(grep -c '>' "$OUTDIR/genomad_virus.fna")"
touch "$OUTDIR/.genomad_done"
