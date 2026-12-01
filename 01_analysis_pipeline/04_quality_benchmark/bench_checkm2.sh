#!/bin/bash
# =============================================================================
# bench_checkm2.sh - CheckM2 (v1.0.2, same DB as CEMG study) on a published
# rumen MAG catalogue for the quality benchmark. Inode-safe: all working files
# in $SLURM_TMPDIR; only quality_report.tsv copied back to /scratch.
# Usage: sbatch --job-name=bench_<cat> bench_checkm2.sh <cat> <pathlist>
# =============================================================================
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=48
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=${WORK_DIR}/quality_benchmark/logs/%x_%j.out
#SBATCH --error=${WORK_DIR}/quality_benchmark/logs/%x_%j.err
set -uo pipefail

CAT="${1:?catalogue name}"
LIST="${2:?path list}"
BENCH=${WORK_DIR}/quality_benchmark
TOOLS=${TOOLS_DIR}
SIF="$TOOLS/containers/checkm2_1.0.2.sif"
DB="$TOOLS/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
THREADS="${SLURM_CPUS_PER_TASK:-48}"
STAGE="${SLURM_TMPDIR:-/tmp}/bench_${CAT}_$$"
IN="$STAGE/genomes"; OUT="$STAGE/out"
TIMEBIN=time

say(){ echo "[$(date "+%F %T")] $*"; }
mkdir -p "$IN" "$OUT" "$BENCH/results"
module load apptainer 2>/dev/null
export APPTAINER_BINDPATH="${SLURM_TMPDIR:-/tmp},/scratch,/project"

[[ -s "$DB"   ]] || { say "FATAL: DB missing $DB"; exit 1; }
[[ -s "$LIST" ]] || { say "FATAL: list missing $LIST"; exit 1; }

say "=== $CAT CheckM2 START (threads=$THREADS) ==="
# Build symlink dir, normalized to .fna, unique basenames (no /project inodes).
n=0; miss=0
while read -r p; do
  [[ -z "$p" ]] && continue
  if [[ ! -f "$p" ]]; then miss=$((miss+1)); continue; fi
  b=$(basename "$p"); b="${b%.*}"
  ln -sf "$p" "$IN/${b}.fna"
  n=$((n+1))
done < "$LIST"
NLINK=$(find -L "$IN" -maxdepth 1 -name "*.fna" | wc -l)
say "$CAT: input=$n  symlinks=$NLINK  missing=$miss"
[[ "$NLINK" -gt 0 ]] || { say "FATAL: 0 symlinks"; exit 1; }
if [[ "$NLINK" -ne "$n" ]]; then say "WARN: basename collision ($n listed vs $NLINK links)"; fi

"$TIMEBIN" -v apptainer exec "$SIF" checkm2 predict \
    --threads "$THREADS" --input "$IN" -x fna \
    --output-directory "$OUT" --database_path "$DB" \
    --tmpdir "$STAGE" --force
rc=$?
[[ $rc -eq 0 && -s "$OUT/quality_report.tsv" ]] || { say "FATAL: CheckM2 rc=$rc"; exit 1; }

cp -f "$OUT/quality_report.tsv" "$BENCH/results/${CAT}_quality_report.tsv"
cp -f "$OUT/checkm2.log" "$BENCH/results/${CAT}_checkm2.log" 2>/dev/null || true
NROW=$(($(wc -l < "$BENCH/results/${CAT}_quality_report.tsv")-1))
say "=== $CAT DONE_OK: $NROW genomes scored -> results/${CAT}_quality_report.tsv ==="
