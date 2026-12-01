#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=0
#SBATCH --exclusive
#SBATCH --time=18:00:00
#SBATCH --job-name=kr_pluspfp_std
#SBATCH --output=${PROJECT_DIR}/logs/%x_%j.out
set -uo pipefail
PROJ=${PROJECT_DIR}
SRC=${WORK_DIR}/pluspfp
SHEET=$PROJ/metadata/read_based_samples.tsv
OUT=$PROJ/results/read_based/taxonomy/pluspfp; mkdir -p $OUT
module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1 || exit 1
DB=${SLURM_TMPDIR}/pluspfp; mkdir -p $DB
echo "[$(date +%T)] node $(hostname); RAM $(free -g|awk '/Mem/{print $2}')G; FULL-LOAD mode (no -M); staging to NVMe $DB ..."
cp $SRC/hash.k2d $SRC/opts.k2d $SRC/taxo.k2d $DB/ || { echo "NVMe copy failed (TmpDisk=$(df -h $SLURM_TMPDIR|tail -1))"; exit 1; }
echo "[$(date +%T)] staged: $(du -sh $DB|cut -f1); NVMe free $(df -h $SLURM_TMPDIR|tail -1|awk '{print $4}')"
n=0
while IFS=$'\t' read -r TYPE SID R1 R2; do
  n=$((n+1)); [ -s "$OUT/$SID.kreport" ] && { echo "skip $SID"; continue; }
  echo "[$(date +%T)] ($n) PlusPFP $SID"
  t0=$SECONDS
  kraken2 --db $DB --threads ${SLURM_CPUS_PER_TASK:-32} --paired --gzip-compressed --confidence 0.1 \
    --output $OUT/$SID.kraken --report $OUT/$SID.kreport "$R1" "$R2" 2> $OUT/$SID.stderr
  rc=$?
  echo "[$(date +%T)] $SID rc=$rc in $((SECONDS-t0))s; $(grep -i 'sequences classified' $OUT/$SID.stderr)"
  [ $rc -ne 0 ] && { echo "FAIL $SID (rc=$rc):"; tail -3 $OUT/$SID.stderr; }
done < $SHEET
echo "=== PLUSPFP_ALL_DONE ($n) ==="
