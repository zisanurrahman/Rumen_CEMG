#!/bin/bash
#SBATCH --job-name=vcemg_a1filter
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=0:40:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --array=1-9
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/a1_filter_%a.out
# STAGE A1 - filter CEMG per-cow assemblies to >=1500bp and prefix contig IDs with C{n}_CEMG_.
# CEMG scaffolds carry plain NODE_* headers (NO provenance) -> prefix here so pooled IDs are
# unique across cows and carry provenance (matches read-based tagged catalog convention).
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
module load seqkit/2.5.1
COW=C${SLURM_ARRAY_TASK_ID}
IN=$CEMG_ASM/$COW/scaffolds.fasta
OUTDIR=$WORK/filtered
OUT=$OUTDIR/${COW}_min1500.fasta
mkdir -p "$OUTDIR"
[ -f "$OUTDIR/${COW}.done" ] && { echo "[$COW] already done"; exit 0; }
[ -f "$IN" ] || { echo "FATAL missing $IN"; exit 1; }
TMP=$SLURM_TMPDIR/$COW; mkdir -p "$TMP"
echo "[$COW] $(date) filtering >=1500bp + prefix ${COW}_CEMG_"
seqkit seq -m 1500 -j $SLURM_CPUS_PER_TASK "$IN" \
  | seqkit replace -p '^' -r "${COW}_CEMG_" -o "$TMP/${COW}_min1500.fasta"
pre=$(seqkit stats -T "$IN" | awk 'NR==2{print $4"\t"$5"\t"$13}')
post=$(seqkit stats -T "$TMP/${COW}_min1500.fasta" | awk 'NR==2{print $4"\t"$5"\t"$13}')
cp "$TMP/${COW}_min1500.fasta" "$OUT"
echo -e "${COW}\tPRE\t${pre}\tPOST\t${post}" > "$OUTDIR/${COW}.stats"
echo "[$COW] $(date) DONE -> $(grep -c '>' "$OUT") contigs"
touch "$OUTDIR/${COW}.done"
