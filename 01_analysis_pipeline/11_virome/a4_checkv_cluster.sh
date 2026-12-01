#!/bin/bash
#SBATCH --job-name=vcemg_a4checkv
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/a4_checkv_cluster.out
# STAGE A4 - pool per-cow union viral contigs (geNomad ids UNION vs2 ids), CheckV end_to_end
# (pass 1: quality + provirus trim), cluster CheckV-trimmed seqs at 95% ANI / 85% AF -> CEMG vOTUs.
# Records per-contig caller membership for the confidence tier.
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/checkv_votu; mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "already done"; exit 0; }
NCPU=$SLURM_CPUS_PER_TASK
W=$SLURM_TMPDIR/cc; mkdir -p "$W"
module load seqkit/2.5.1 blast+/2.14.1
set +u; source $ENVS/env_genomad/bin/activate; set -u

# 1) per-cow union -> pooled viral contigs + caller membership table
: > "$W/all_viral.fasta"
: > "$OUT/contig_callers.tsv"   # contig_id <TAB> genomad(0/1) <TAB> vs2(0/1)
for COW in C1 C2 C3 C4 C5 C6 C7 C8 C9; do
  cd_dir=$WORK/viral_id/$COW
  [ -s "$cd_dir/genomad_ids.txt" ] || { echo "WARN: no genomad ids for $COW"; continue; }
  gids="$cd_dir/genomad_ids.txt"
  vids="$cd_dir/vs2_ids.txt"; [ -f "$vids" ] || vids=/dev/null
  cat "$gids" "$vids" 2>/dev/null | sort -u > "$cd_dir/${COW}_viral_ids.txt"
  seqkit grep -f "$cd_dir/${COW}_viral_ids.txt" "$WORK/filtered/${COW}_min1500.fasta" >> "$W/all_viral.fasta"
  # caller membership
  awk 'NR==FNR{g[$1]=1;next}{print $1"\t"(($1 in g)?1:0)}' "$gids" "$cd_dir/${COW}_viral_ids.txt" > "$W/gcol_$COW"
  awk 'NR==FNR{v[$1]=1;next}{print (($1 in v)?1:0)}' "$vids" "$cd_dir/${COW}_viral_ids.txt" > "$W/vcol_$COW"
  paste "$W/gcol_$COW" "$W/vcol_$COW" >> "$OUT/contig_callers.tsv"
done
NPOOL=$(grep -c '>' "$W/all_viral.fasta")
echo "pooled viral contigs: $NPOOL"
[ "$NPOOL" -gt 0 ] || { echo "FATAL: no pooled viral contigs"; exit 1; }

# 2) CheckV pass 1 (quality + provirus trimming)
checkv end_to_end "$W/all_viral.fasta" "$W/checkv" -t $NCPU -d "$CHECKV_DB" > "$OUT/checkv_pass1.log" 2>&1
cp "$W/checkv/quality_summary.tsv" "$OUT/checkv_quality_summary_pass1.tsv"
cat "$W/checkv/viruses.fna" "$W/checkv/proviruses.fna" > "$W/checkv_seqs.fna"
echo "checkv trimmed seqs: $(grep -c '>' "$W/checkv_seqs.fna")"

# 3) cluster at 95% ANI / 85% AF (MIUViG; CheckV anicalc + aniclust)
makeblastdb -in "$W/checkv_seqs.fna" -dbtype nucl -out "$W/db" > /dev/null 2>&1
blastn -query "$W/checkv_seqs.fna" -db "$W/db" -outfmt '6 std qlen slen' \
  -max_target_seqs 10000 -num_threads $NCPU -out "$W/blast.tsv"
anicalc -i "$W/blast.tsv" -o "$W/ani.tsv"
aniclust --fna "$W/checkv_seqs.fna" --ani "$W/ani.tsv" \
  --out "$W/clusters.tsv" --min_ani 95 --min_tcov 85 --min_qcov 0
cp "$W/clusters.tsv" "$OUT/votu_clusters.tsv"

# 4) representatives -> CEMG vOTU catalogue
cut -f1 "$W/clusters.tsv" > "$W/reps.txt"
seqkit grep -f "$W/reps.txt" "$W/checkv_seqs.fna" -o "$OUT/cemg_votu_catalogue.fasta"
# persist trimmed seqs (needed for pass-2 CheckV on reps)
cp "$W/checkv_seqs.fna" "$OUT/checkv_trimmed_all.fna"
NVOTU=$(wc -l < "$W/clusters.tsv"); NREP=$(grep -c '>' "$OUT/cemg_votu_catalogue.fasta")
echo "CEMG vOTUs (clusters): $NVOTU  reps in catalogue: $NREP"
touch "$OUT/.done"
