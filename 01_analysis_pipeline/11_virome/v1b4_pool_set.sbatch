#!/bin/bash
#SBATCH --job-name=v15_v1b4_pool
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
# Pooled step = v1c_pool.sbatch (b1_cocluster.sh rule: blastn -max_target_seqs 25000; anicalc;
# aniclust 95/85, min_qcov 0), tags via v1c_tag.py, CheckV on pooled reps. usage: v1b4_pool_set.sbatch vs2|union
set -euo pipefail
SET=$1
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
OUT=$R/out/v1c_$SET; mkdir -p "$OUT"
W=$SLURM_TMPDIR/bb; mkdir -p "$W"; NCPU=$SLURM_CPUS_PER_TASK
for a in CEMG RF; do [ -f $R/out/v1b3_${a}_${SET}/.done ] || { echo "FATAL v1b3 $a $SET not done"; exit 1; }; done
module load seqkit/2.5.1 blast+/2.14.1 python/3.11
set +u; source $ENVS/env_genomad/bin/activate; set -u
cat $R/out/v1b3_CEMG_${SET}/CEMG_votu_catalogue.fasta $R/out/v1b3_RF_${SET}/RF_votu_catalogue.fasta > "$W/pool.fna"
echo "pooled: $(grep -c '>' $W/pool.fna)"
makeblastdb -in "$W/pool.fna" -dbtype nucl -out "$W/db" > /dev/null
blastn -query "$W/pool.fna" -db "$W/db" -outfmt '6 std qlen slen' -max_target_seqs 25000 -num_threads $NCPU -out "$W/blast.tsv"
anicalc -i "$W/blast.tsv" -o "$W/ani.tsv"
aniclust --fna "$W/pool.fna" --ani "$W/ani.tsv" --out "$OUT/harmonised_clusters.tsv" --min_ani 95 --min_tcov 85 --min_qcov 0
python3 $R/scripts/v1c_tag.py "$OUT/harmonised_clusters.tsv" $R/out/v1b3_CEMG_${SET}/votu_clusters.tsv $R/out/v1b3_RF_${SET}/votu_clusters.tsv \
  "$OUT/harmonised_membership.tsv" "$OUT/HARMONISED_SUMMARY.txt"
cut -f1 "$OUT/harmonised_clusters.tsv" > "$W/reps.txt"
seqkit grep -f "$W/reps.txt" "$W/pool.fna" -o "$OUT/harmonised_votu_catalogue.fasta"
[ "$(grep -c '>' $OUT/harmonised_votu_catalogue.fasta)" -eq "$(wc -l < $W/reps.txt)" ] || { echo FATAL reps; exit 1; }
checkv end_to_end "$OUT/harmonised_votu_catalogue.fasta" "$W/cv2" -t $NCPU -d "$CHECKV_DB" > "$OUT/checkv_reps.log" 2>&1
cp "$W/cv2/quality_summary.tsv" "$OUT/checkv_quality_summary_reps.tsv"
touch "$OUT/.done"; echo DONE_OK
