#!/bin/bash
#SBATCH --job-name=vcemg_a5conf
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/a5_confidence.out
# STAGE A5 - CheckV pass 2 on the vOTU representatives (per-rep quality) + confidence tier.
# high_confidence = (CheckV >= Medium) OR (>=1 geNomad hallmark) OR (VS2 positive). Reports the
# number of CEMG vOTUs at CheckV Medium or better.
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/checkv_votu
NCPU=$SLURM_CPUS_PER_TASK
W=$SLURM_TMPDIR/cv2; mkdir -p "$W"
set +u; source $ENVS/env_genomad/bin/activate; set -u
[ -f "$OUT/cemg_votu_catalogue.fasta" ] || { echo "FATAL: no catalogue"; exit 1; }

# CheckV pass 2 on reps (idempotent)
if [ ! -f "$OUT/checkv_quality_summary_reps.tsv" ]; then
  checkv end_to_end "$OUT/cemg_votu_catalogue.fasta" "$W/checkv2" -t $NCPU -d "$CHECKV_DB" > "$OUT/checkv_pass2.log" 2>&1
  cp "$W/checkv2/quality_summary.tsv" "$OUT/checkv_quality_summary_reps.tsv"
fi

# pool geNomad per-cow summaries (hallmark counts) and VS2 ids
: > "$W/genomad_all_summary.tsv"
: > "$W/vs2_all_ids.txt"
for COW in C1 C2 C3 C4 C5 C6 C7 C8 C9; do
  gs=$WORK/viral_id/$COW/genomad_virus_summary.tsv
  [ -f "$gs" ] && awk 'NR>1' "$gs" >> "$W/genomad_all_summary.tsv"
  vi=$WORK/viral_id/$COW/vs2_ids.txt
  [ -f "$vi" ] && cat "$vi" >> "$W/vs2_all_ids.txt"
done
sort -u "$W/vs2_all_ids.txt" > "$OUT/vs2_all_ids.txt"
cp "$W/genomad_all_summary.tsv" "$OUT/genomad_all_summary.tsv"

python3 $WORK/scripts/build_confidence.py \
  --reps "$OUT/cemg_votu_catalogue.fasta" \
  --checkv "$OUT/checkv_quality_summary_reps.tsv" \
  --genomad "$OUT/genomad_all_summary.tsv" \
  --vs2 "$OUT/vs2_all_ids.txt" \
  --out "$OUT/cemg_votu_quality.tsv" \
  --summary "$OUT/STAGE_A_SUMMARY.txt"
echo "=== STAGE A SUMMARY ==="; cat "$OUT/STAGE_A_SUMMARY.txt"
touch "$OUT/.confidence_done"
