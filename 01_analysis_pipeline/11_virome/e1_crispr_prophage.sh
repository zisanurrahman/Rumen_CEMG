#!/bin/bash
#SBATCH --job-name=vcemg_e1host
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/e1_crispr_prophage.out
# STAGE E tiers 1 & 4 - CRISPR spacers (highest, strain-level) + prophage blastn (lowest) vs the
# COMBINED vOTU catalogue. Host refs = 412 CEMG reps UNION unbinned >=10kb (e0).
# GTDB lineage from gtdbtk_412_tax_compact.tsv. No isolate genomes.
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
module load blast+/2.14.1
OUT=$WORK/host; mkdir -p "$OUT"
REPS_REFS=${WORK_DIR}/rumen_isolates/virome_v2/stageF_cemg_refs
VOTU=$WORK/combined/combined_votu_catalogue.fasta
NCPU=$SLURM_CPUS_PER_TASK
W=$SLURM_TMPDIR/e1; mkdir -p "$W"
[ -f "$VOTU" ] || { echo "FATAL missing combined catalogue"; exit 1; }

# combine reps + unbinned spacers / prophages
cat "$REPS_REFS/cemg_all_spacers.fasta" "$OUT/refs/cemg_unbinned_spacers.fasta" 2>/dev/null > "$OUT/all_spacers.fasta"
cat "$REPS_REFS/cemg_prophages.fasta"   "$OUT/refs/cemg_unbinned_prophages.fasta" 2>/dev/null > "$OUT/all_prophages.fasta"
echo "spacers total: $(grep -c '>' "$OUT/all_spacers.fasta")  prophages total: $(grep -c '>' "$OUT/all_prophages.fasta")"

makeblastdb -in "$VOTU" -dbtype nucl -out "$W/votu" >/dev/null 2>&1

# 1) CRISPR spacers vs vOTUs (near-full-length spacer, <=1 mismatch+gap) - inherited filter
blastn -task blastn-short -query "$OUT/all_spacers.fasta" -db "$W/votu" -dust no -word_size 7 -evalue 1 \
  -num_threads $NCPU -max_target_seqs 50 \
  -outfmt '6 qseqid sseqid pident length mismatch gaps qlen slen qstart qend sstart send evalue bitscore' \
  -out "$OUT/spacer_vs_votu.blast"
# field 6 is `gaps` (total gapped bases), not `gapopen`, so a 5-bp indel scores 5 and fails the
# "<=1 mismatch+gap" protospacer criterion.
awk -F'\t' '$4>=$7-1 && ($5+$6)<=1' "$OUT/spacer_vs_votu.blast" > "$OUT/spacer_links.filt.tsv"

# 2) prophages vs vOTUs (>=95% id, >=1kb or >=50% qlen) - inherited filter
blastn -query "$OUT/all_prophages.fasta" -db "$W/votu" -num_threads $NCPU -max_target_seqs 50 \
  -outfmt '6 qseqid sseqid pident length mismatch gaps qlen slen qstart qend sstart send evalue bitscore' \
  -out "$OUT/prophage_vs_votu.blast"
awk -F'\t' '$3>=95 && ($4>=1000 || $4>=0.5*$7)' "$OUT/prophage_vs_votu.blast" > "$OUT/prophage_links.filt.tsv"

echo "spacer filtered: $(wc -l < "$OUT/spacer_links.filt.tsv")  prophage filtered: $(wc -l < "$OUT/prophage_links.filt.tsv")"

# 3) merge tiers into host_final (CRISPR > iPHoP(if present) > prophage) + GTDB lineage
module load scipy-stack/2024a
# iPHoP results come from e2b_iphop_merge.sh. If iPHoP chunks exist but the merge does not,
# stop: that is a pipeline-order error, not missing iPHoP data.
IPHOP_ARG=""
IPHOP_MERGED="$OUT/iphop/iphop_genus_merged.csv"
if [ -s "$IPHOP_MERGED" ]; then
  IPHOP_ARG="--iphop $IPHOP_MERGED"
  echo "iPHoP tier-2: using $IPHOP_MERGED ($(( $(wc -l < "$IPHOP_MERGED") - 1 )) predictions)"
elif compgen -G "$OUT/iphop/chunk_*/Host_prediction_to_genus_m90.csv" > /dev/null; then
  echo "FATAL: iPHoP chunk predictions exist but $IPHOP_MERGED is missing."
  echo "       Run e2b_iphop_merge.sh first, or tier-2 hosts will be dropped."
  exit 1
else
  echo "iPHoP tier-2: no iPHoP output present — proceeding with CRISPR + prophage only"
fi
python3 $WORK/scripts/build_host_e1.py \
  --spacer "$OUT/spacer_links.filt.tsv" --prophage "$OUT/prophage_links.filt.tsv" \
  --gtdb "$CEMG_GTDB" $IPHOP_ARG \
  --out "$OUT/cemg_votu_host_final.tsv" --summary "$OUT/STAGE_E_SUMMARY.txt"
echo "=== STAGE E SUMMARY ==="; cat "$OUT/STAGE_E_SUMMARY.txt"
touch "$OUT/.e1_done"
