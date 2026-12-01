#!/bin/bash
#SBATCH --job-name=cemg_gunc
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=6:00:00
#SBATCH --output=${PROJECT_DIR}/coauthor_rev_2026-08/logs/p3_gunc_%j.log
# GUNC chimerism screen on the 412 representative MAGs.
#
# Runs on the nucleotide genomes, not the Bakta proteins: Bakta protein headers carry no contig
# identifier, so GUNC would collapse each genome into one pseudo-contig, which cannot be scored for
# chimerism. GUNC calls genes itself here (prodigal), preserving contig identity.
set -uo pipefail
BASE=${PROJECT_DIR}
WORK=$BASE/coauthor_rev_2026-08
REPS=$BASE/results/catalog/representatives_final
OUTD=$WORK/p3_gunc/out_nuc
GUNC=${TOOLS_DIR}/envs/pg_gunc/bin/gunc
DB=${DB_DIR}/gunc/gunc_db_gtdb95.dmnd
mkdir -p "$OUTD"
export PATH=${TOOLS_DIR}/envs/pg_gunc/bin:$PATH
export TMPDIR=$SLURM_TMPDIR

n=$(ls "$REPS"/*.fa 2>/dev/null | wc -l)
echo "input genomes: $n (.fa)"
[ "$n" -eq 412 ] || { echo "FATAL expected 412 genomes, found $n"; exit 1; }
command -v prodigal >/dev/null || echo "NOTE: prodigal not on PATH; GUNC ships its own caller"

"$GUNC" run --input_dir "$REPS" --file_suffix .fa \
  --db_file "$DB" --threads "${SLURM_CPUS_PER_TASK:-32}" \
  --temp_dir "$SLURM_TMPDIR" \
  --out_dir "$OUTD" --detailed_output
RC=$?
echo "gunc exit=$RC"
[ $RC -eq 0 ] || exit $RC

F=$(ls "$OUTD"/GUNC*maxCSS*.tsv 2>/dev/null | head -1)
echo "=== result file: $F ==="
# Guard against the same degenerate outcome: if every genome reports one contig, the
# screen is uninformative regardless of what pass.GUNC says.
NC1=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $(h["n_contigs"])==1' "$F" | wc -l)
TOT=$(($(wc -l < "$F") - 1))
echo "genomes reporting n_contigs==1: $NC1 / $TOT"
if [ "$NC1" -eq "$TOT" ]; then
  echo "FATAL: every genome collapsed to a single contig again -- screen is UNINFORMATIVE, do not report it"
  exit 1
fi
echo "=== pass.GUNC ==="
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $(h["pass.GUNC"])}' "$F" | sort | uniq -c
cp "$F" "$WORK/results/GUNC_maxCSS_nucleotide.tsv"
touch "$WORK/p3_gunc/DONE_NUC"
