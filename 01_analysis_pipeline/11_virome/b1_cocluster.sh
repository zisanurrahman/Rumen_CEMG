#!/bin/bash
#SBATCH --job-name=vcemg_b1cocl
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/b1_cocluster.out
# STAGE B - co-cluster CEMG vOTUs with the RF 15,515 vOTU catalogue at 95% ANI / 85% AF ->
# non-redundant combined catalogue + source tags (RF-only / CEMG-only / shared).
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/combined; mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "already done"; exit 0; }
NCPU=$SLURM_CPUS_PER_TASK
W=$SLURM_TMPDIR/bb; mkdir -p "$W"
CEMG_CAT=$WORK/checkv_votu/cemg_votu_catalogue.fasta
[ -f "$CEMG_CAT" ] || { echo "FATAL missing CEMG catalogue $CEMG_CAT"; exit 1; }
[ -f "$RF_VOTU" ] || { echo "FATAL missing RF catalogue $RF_VOTU"; exit 1; }
module load seqkit/2.5.1 blast+/2.14.1
set +u; source $ENVS/env_genomad/bin/activate; set -u

# pool (ids are unique: CEMG ids carry _CEMG_, RF ids do not) and record source id sets
grep '^>' "$CEMG_CAT" | sed 's/^>//; s/ .*//' | sort -u > "$OUT/cemg_ids.txt"
grep '^>' "$RF_VOTU"  | sed 's/^>//; s/ .*//' | sort -u > "$OUT/rf_ids.txt"
cat "$CEMG_CAT" "$RF_VOTU" > "$W/pool.fna"
echo "pooled seqs: $(grep -c '>' "$W/pool.fna")  (CEMG=$(wc -l < "$OUT/cemg_ids.txt") RF=$(wc -l < "$OUT/rf_ids.txt"))"

# all-vs-all + 95/85 clustering
makeblastdb -in "$W/pool.fna" -dbtype nucl -out "$W/db" > /dev/null 2>&1
blastn -query "$W/pool.fna" -db "$W/db" -outfmt '6 std qlen slen' \
  -max_target_seqs 25000 -num_threads $NCPU -out "$W/blast.tsv"
anicalc -i "$W/blast.tsv" -o "$W/ani.tsv"
aniclust --fna "$W/pool.fna" --ani "$W/ani.tsv" \
  --out "$OUT/combined_clusters.tsv" --min_ani 95 --min_tcov 85 --min_qcov 0

# tag clusters + extract combined catalogue reps
python3 $WORK/scripts/build_combined.py \
  --clusters "$OUT/combined_clusters.tsv" \
  --cemg_ids "$OUT/cemg_ids.txt" --rf_ids "$OUT/rf_ids.txt" \
  --membership "$OUT/combined_votu_membership.tsv" \
  --reps_list "$W/reps.txt" --summary "$OUT/STAGE_B_SUMMARY.txt"
seqkit grep -f "$W/reps.txt" "$W/pool.fna" -o "$OUT/combined_votu_catalogue.fasta"
echo "combined reps in catalogue: $(grep -c '>' "$OUT/combined_votu_catalogue.fasta")"
echo "=== STAGE B SUMMARY ==="; cat "$OUT/STAGE_B_SUMMARY.txt"
touch "$OUT/.done"
