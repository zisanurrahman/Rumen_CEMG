#!/bin/bash
#SBATCH --job-name=v15_v1b3_armset
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
# Same steps as v1b_arm_checkv_cluster.sbatch (= a4_checkv_cluster.sh recipe):
# CheckV end_to_end (provirus trim) -> blastn/anicalc/aniclust 95% ANI, 85% of shorter (min_tcov 85, min_qcov 0).
# SET=vs2: VS2 ids only; SET=union: geNomad ids UNION VS2 ids (the published CEMG recipe).
# CEMG ids = published viral_id/{genomad,vs2}_ids.txt; RF ids = v1a genomad + v1b1 VS2 (CEMG recipe).
# Writes contig_callers.tsv (contig, genomad 0/1, vs2 0/1). CEMG union = baseline control vs published checkv_votu.
# usage: sbatch --job-name=v1b3_ARM_SET v1b3_arm_set.sbatch CEMG|RF vs2|union
set -euo pipefail
ARM=$1; SET=$2
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
OUT=$R/out/v1b3_${ARM}_${SET}; mkdir -p "$OUT"
W=$SLURM_TMPDIR/cc; mkdir -p "$W"; NCPU=$SLURM_CPUS_PER_TASK
module load seqkit/2.5.1 blast+/2.14.1
set +u; source $ENVS/env_genomad/bin/activate; set -u
: > "$W/all_viral.fasta"; : > "$OUT/per_cow_counts.tsv"; : > "$OUT/contig_callers.tsv"; : > "$OUT/input_md5.txt"
for COW in C1 C2 C3 C4 C5 C6 C7 C8 C9; do
  if [ "$ARM" = CEMG ]; then
    G=$CEMG/virome_cemg/viral_id/$COW/genomad_ids.txt; V=$CEMG/virome_cemg/viral_id/$COW/vs2_ids.txt; FA=$WORK/filtered/${COW}_min1500.fasta
  elif [ "$ARM" = RF ]; then
    G=$R/out/v1_rf_genomad/$COW/genomad_ids.txt; V=$R/out/v1b1_vs2_RF/$COW/vs2_ids.txt; FA=$R/out/v1_rf_genomad/$COW/${COW}_min1500.fasta
    [ -f $R/out/v1b1_vs2_RF/$COW/.vs2_done ] || { echo "FATAL RF $COW VS2 not done"; exit 1; }
  else echo "FATAL arm"; exit 1; fi
  for f in "$G" "$V" "$FA"; do [ -f "$f" ] || { echo "FATAL missing $f"; exit 1; }; done
  sort -u "$G" > $W/g.txt; sort -u "$V" > $W/v.txt
  if [ "$SET" = vs2 ]; then cp $W/v.txt $W/ids.txt
  elif [ "$SET" = union ]; then sort -u $W/g.txt $W/v.txt > $W/ids.txt
  else echo "FATAL set"; exit 1; fi
  [ -s $W/ids.txt ] || { echo "FATAL empty ids $ARM $SET $COW"; exit 1; }
  seqkit grep -f $W/ids.txt "$FA" > "$W/$COW.fa"
  ni=$(wc -l < $W/ids.txt); ns=$(grep -c '>' "$W/$COW.fa")
  [ "$ni" -eq "$ns" ] || { echo "FATAL $ARM $SET $COW ids=$ni seqs=$ns"; exit 1; }
  awk 'FILENAME==ARGV[1]{g[$1]=1;next} FILENAME==ARGV[2]{v[$1]=1;next} {print $1"\t"(($1 in g)?1:0)"\t"(($1 in v)?1:0)}' $W/g.txt $W/v.txt $W/ids.txt >> "$OUT/contig_callers.tsv"
  printf '%s\t%s\t%s\tgenomad=%s\tvs2=%s\tboth=%s\n' "$ARM" "$COW" "$ni" "$(wc -l < $W/g.txt)" "$(wc -l < $W/v.txt)" "$(comm -12 $W/g.txt $W/v.txt | wc -l)" | tee -a "$OUT/per_cow_counts.tsv"
  cat "$W/$COW.fa" >> "$W/all_viral.fasta"
  md5sum "$G" "$V" >> "$OUT/input_md5.txt"
done
echo "pooled $ARM $SET contigs: $(grep -c '>' "$W/all_viral.fasta")"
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
echo "$ARM $SET vOTUs: $nc"
if [ "$ARM" = CEMG ] && [ "$SET" = union ]; then
  PC=$CEMG/virome_cemg/checkv_votu/votu_clusters.tsv
  [ -f "$PC" ] || PC=$WORK/checkv_votu/votu_clusters.tsv
  echo "BASELINE published CEMG union clusters ($PC): $(wc -l < $PC); new: $nc"
  if cmp -s <(sort $PC) <(sort $OUT/votu_clusters.tsv); then echo "BASELINE CEMG union clustering IDENTICAL"; else echo "BASELINE CEMG union clustering DIFFERS: same reps $(comm -12 <(cut -f1 $PC | sort) <(cut -f1 $OUT/votu_clusters.tsv | sort) | wc -l)"; fi
fi
touch "$OUT/.done"; echo DONE_OK
