#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=16
#SBATCH --mem=249G
#SBATCH --time=4:00:00
#SBATCH --array=1-107%8
#SBATCH --job-name=kr_public_cls
#SBATCH --output=${PROJECT_DIR}/logs/kr_public_cls_%A_%a.out
# Re-classify all 107 read-based samples (98 CEMG + 9 RF) against the public-only Kraken2 DB
# at --confidence 0.1, with the database fully loaded into memory (no --memory-mapping).
set -uo pipefail
PROJ=${PROJECT_DIR}
DB=${DB_DIR}/kraken2_public_rumen
SHEET=$PROJ/metadata/read_based_samples.tsv
OUT=$PROJ/results/read_based/taxonomy/public; mkdir -p "$OUT"
module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1 || exit 1
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SHEET")
TYPE=$(echo "$LINE" | cut -f1); SID=$(echo "$LINE" | cut -f2); R1=$(echo "$LINE" | cut -f3); R2=$(echo "$LINE" | cut -f4)
[ -n "$SID" ] || { echo "no sample at row $SLURM_ARRAY_TASK_ID"; exit 1; }
[ -f "$OUT/$SID.kreport" ] && { echo "[$SID] done, skip"; exit 0; }
[ -f "$R1" ] && [ -f "$R2" ] || { echo "FATAL missing reads $R1 $R2"; exit 1; }
echo "[$(date +%T)] $SID ($TYPE) FULL-LOAD kraken2 vs public DB (RAM $(free -g|awk '/Mem/{print $2}')G)"
kraken2 --db "$DB" --threads ${SLURM_CPUS_PER_TASK:-16} --paired --gzip-compressed --confidence 0.1 \
  --output "$OUT/$SID.kraken" --report "$OUT/$SID.kreport" "$R1" "$R2" 2> "$OUT/$SID.stderr"
RC=$?
[ $RC -eq 0 ] || { echo "[$SID] kraken2 FAILED rc=$RC"; tail -5 "$OUT/$SID.stderr"; exit $RC; }
# classified % from stderr
grep -iE "classified|unclassified" "$OUT/$SID.stderr"
PCT=$(grep -iE "sequences classified" "$OUT/$SID.stderr" | grep -oE "\(([0-9.]+)%\)" | tr -d "()%" | head -1)
printf "%s\t%s\t%s\n" "$SID" "$TYPE" "$PCT" > "$OUT/$SID.rate"
# compress per-read output to save space
gzip -f "$OUT/$SID.kraken" 2>/dev/null || true
echo "[$(date +%T)] [$SID] classified=${PCT}%"
