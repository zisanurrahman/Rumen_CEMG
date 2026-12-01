#!/bin/bash
#SBATCH --job-name=cemg_gunc
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=8:00:00
#SBATCH --output=${PROJECT_DIR}/coauthor_rev_2026-08/logs/p3_gunc_%j.log
# GUNC chimerism screen on the 412 representative MAGs (protein input).
# Runs on the bakta protein calls (--gene_calls) so GUNC does not re-predict genes,
# keeping the gene set identical to the one gapseq built the GEMs from.
set -uo pipefail
BASE=${PROJECT_DIR}
WORK=$BASE/coauthor_rev_2026-08
FAA=$WORK/p3_gunc/faa
OUTD=$WORK/p3_gunc/out
GUNC=${TOOLS_DIR}/envs/pg_gunc/bin/gunc
DB=${DB_DIR}/gunc/gunc_db_gtdb95.dmnd
mkdir -p "$FAA" "$OUTD"

n=0
for f in $BASE/results/annotation/bakta/*/*.faa; do
  ln -sf "$f" "$FAA/$(basename "$f")"; n=$((n+1))
done
echo "linked $n protein files"
[ "$n" -eq 412 ] || echo "WARNING expected 412 .faa, linked $n"

export PATH=${TOOLS_DIR}/envs/pg_gunc/bin:$PATH
"$GUNC" run --input_dir "$FAA" --gene_calls --file_suffix .faa \
  --db_file "$DB" --threads "${SLURM_CPUS_PER_TASK:-32}" \
  --out_dir "$OUTD" --detailed_output
RC=$?
echo "gunc exit=$RC"
if [ $RC -eq 0 ]; then
  cp "$OUTD"/GUNC*.tsv "$WORK/results/" 2>/dev/null
  echo "=== chimera calls ==="
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i} NR>1{print $(h["pass.GUNC"])}' "$OUTD"/GUNC*maxCSS*.tsv | sort | uniq -c
  touch "$WORK/p3_gunc/DONE"
fi
exit $RC
