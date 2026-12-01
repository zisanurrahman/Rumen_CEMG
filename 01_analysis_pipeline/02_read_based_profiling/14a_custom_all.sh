#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --job-name=kr_custom_all
#SBATCH --output=${PROJECT_DIR}/logs/%x_%A_%a.out
set -uo pipefail
PROJ=${PROJECT_DIR}
DB=${DB_DIR}/kraken2_custom
SHEET=$PROJ/metadata/read_based_samples.tsv
OUT=$PROJ/results/read_based/taxonomy/custom; mkdir -p $OUT
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $SHEET); SID=$(echo "$L"|cut -f2); R1=$(echo "$L"|cut -f3); R2=$(echo "$L"|cut -f4)
[ -n "$SID" ] || exit 1
[ -s "$OUT/$SID.kreport" ] && { echo "skip $SID"; exit 0; }
module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1 || exit 1
kraken2 --db $DB --threads ${SLURM_CPUS_PER_TASK:-16} --paired --gzip-compressed --confidence 0.1 \
  --output $OUT/$SID.kraken --report $OUT/$SID.kreport "$R1" "$R2" 2> $OUT/$SID.stderr
grep -i classified $OUT/$SID.stderr; echo "DONE $SID"
