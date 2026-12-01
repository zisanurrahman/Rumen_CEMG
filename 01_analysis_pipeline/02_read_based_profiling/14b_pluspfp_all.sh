#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=400G
#SBATCH --time=24:00:00
#SBATCH --job-name=kr_pluspfp_all
#SBATCH --output=${PROJECT_DIR}/logs/%x_%j.out
set -uo pipefail
PROJ=${PROJECT_DIR}
SRC=${WORK_DIR}/pluspfp
SHEET=$PROJ/metadata/read_based_samples.tsv
OUT=$PROJ/results/read_based/taxonomy/pluspfp; mkdir -p $OUT
module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1 || exit 1
DB=${SLURM_TMPDIR}/pluspfp; mkdir -p $DB
echo "[$(date +%T)] staging PlusPFP (222G) to NVMe $DB ..."
cp $SRC/hash.k2d $SRC/opts.k2d $SRC/taxo.k2d $DB/ || { echo "NVMe copy failed (TmpDisk=$(df -h $SLURM_TMPDIR|tail -1))"; exit 1; }
echo "[$(date +%T)] staged: $(du -sh $DB|cut -f1); NVMe free $(df -h $SLURM_TMPDIR|tail -1|awk '{print $4}')"
n=0
while IFS=$'\t' read -r TYPE SID R1 R2; do
  n=$((n+1)); [ -s "$OUT/$SID.kreport" ] && { echo "skip $SID"; continue; }
  echo "[$(date +%T)] ($n) PlusPFP $SID"
  kraken2 --db $DB --memory-mapping --threads ${SLURM_CPUS_PER_TASK:-32} --paired --gzip-compressed --confidence 0.1 \
    --output $OUT/$SID.kraken --report $OUT/$SID.kreport "$R1" "$R2" 2> $OUT/$SID.stderr
  grep -i classified $OUT/$SID.stderr
done < $SHEET
echo "=== PLUSPFP_ALL_DONE ($n) ==="
