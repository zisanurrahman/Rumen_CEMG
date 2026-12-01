#!/bin/bash
#SBATCH --job-name=v15_v1b_arm
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/v1b_%x_%j.out
# Harmonised virome, step 2 (per arm): geNomad-called contigs only (no VirSorter2) -> CheckV end_to_end (provirus trim)
# -> blastn + anicalc/aniclust 95% ANI / 85% AF of the shorter (min_tcov 85, min_qcov 0) = a4_checkv_cluster.sh recipe.
# usage: sbatch --job-name=v1b_CEMG v1b_arm_checkv_cluster.sbatch CEMG|RF
set -euo pipefail
ARM=$1
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
OUT=$R/out/v1b_$ARM; mkdir -p "$OUT"
W=$SLURM_TMPDIR/cc; mkdir -p "$W"
NCPU=$SLURM_CPUS_PER_TASK
module load seqkit/2.5.1 blast+/2.14.1
set +u; source $ENVS/env_genomad/bin/activate; set -u
: > "$W/all_viral.fasta"; : > "$OUT/per_cow_counts.tsv"
for COW in C1 C2 C3 C4 C5 C6 C7 C8 C9; do
  if [ "$ARM" = CEMG ]; then
    IDS=$CEMG/virome_cemg/viral_id/$COW/genomad_ids.txt
    FA=$WORK/filtered/${COW}_min1500.fasta
  elif [ "$ARM" = RF ]; then
    IDS=$R/out/v1_rf_genomad/$COW/genomad_ids.txt
    FA=$R/out/v1_rf_genomad/$COW/${COW}_min1500.fasta
    [ -f "$R/out/v1_rf_genomad/$COW/.genomad_done" ] || { echo "FATAL RF $COW geNomad not done"; exit 1; }
  else echo "FATAL arm $ARM"; exit 1; fi
  [ -s "$IDS" ] && [ -s "$FA" ] || { echo "FATAL missing $IDS or $FA"; exit 1; }
  seqkit grep -f "$IDS" "$FA" > "$W/$COW.fa"
  ni=$(wc -l < "$IDS"); ns=$(grep -c '>' "$W/$COW.fa")
  [ "$ni" -eq "$ns" ] || { echo "FATAL $ARM $COW ids=$ni seqs=$ns"; exit 1; }
  printf '%s\t%s\t%s\n' "$ARM" "$COW" "$ni" | tee -a "$OUT/per_cow_counts.tsv"
  cat "$W/$COW.fa" >> "$W/all_viral.fasta"
  md5sum "$IDS" >> "$OUT/input_md5.txt"
done
echo "pooled $ARM geNomad contigs: $(grep -c '>' "$W/all_viral.fasta")"
echo "checkv_version: $(checkv -h 2>&1 | grep -i -m1 version || pip show checkv 2>/dev/null | grep -i ^version)"
checkv end_to_end "$W/all_viral.fasta" "$W/checkv" -t $NCPU -d "$CHECKV_DB" > "$OUT/checkv_pass1.log" 2>&1
cp "$W/checkv/quality_summary.tsv" "$OUT/checkv_quality_summary_pass1.tsv"
cat "$W/checkv/viruses.fna" "$W/checkv/proviruses.fna" > "$OUT/checkv_trimmed_all.fna"
echo "checkv trimmed seqs: $(grep -c '>' "$OUT/checkv_trimmed_all.fna")"
makeblastdb -in "$OUT/checkv_trimmed_all.fna" -dbtype nucl -out "$W/db" > /dev/null
blastn -query "$OUT/checkv_trimmed_all.fna" -db "$W/db" -outfmt '6 std qlen slen' -max_target_seqs 10000 -num_threads $NCPU -out "$W/blast.tsv"
anicalc -i "$W/blast.tsv" -o "$W/ani.tsv"
aniclust --fna "$OUT/checkv_trimmed_all.fna" --ani "$W/ani.tsv" --out "$OUT/votu_clusters.tsv" --min_ani 95 --min_tcov 85 --min_qcov 0
cut -f1 "$OUT/votu_clusters.tsv" > "$W/reps.txt"
seqkit grep -f "$W/reps.txt" "$OUT/checkv_trimmed_all.fna" -o "$OUT/${ARM}_votu_catalogue.fasta"
nc=$(wc -l < "$OUT/votu_clusters.tsv"); nr=$(grep -c '>' "$OUT/${ARM}_votu_catalogue.fasta")
[ "$nc" -eq "$nr" ] || { echo "FATAL clusters=$nc reps=$nr"; exit 1; }
echo "$ARM vOTUs: $nc"
touch "$OUT/.done"
