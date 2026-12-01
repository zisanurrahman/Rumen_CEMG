#!/bin/bash
# RUG (Stewart 2019, 4941 MAGs) CheckM2 v1.0.2 same DB. Extract mags/ subtree +
# gunzip into $SLURM_TMPDIR (inode/space safe), score, copy report back.
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=48
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --job-name=bench_rug
#SBATCH --output=${WORK_DIR}/quality_benchmark/logs/%x_%j.out
#SBATCH --error=${WORK_DIR}/quality_benchmark/logs/%x_%j.err
set -uo pipefail
BENCH=${WORK_DIR}/quality_benchmark
TAR=$BENCH/rug/rug2.tar.gz
TOOLS=${TOOLS_DIR}
SIF="$TOOLS/containers/checkm2_1.0.2.sif"
DB="$TOOLS/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
THREADS="${SLURM_CPUS_PER_TASK:-48}"
STAGE="${SLURM_TMPDIR:-/tmp}"
IN="$STAGE/mags"; OUT="$STAGE/out"
TIMEBIN=time
say(){ echo "[$(date "+%F %T")] $*"; }
module load apptainer 2>/dev/null
export APPTAINER_BINDPATH="${SLURM_TMPDIR:-/tmp},/scratch,/project"
mkdir -p "$OUT" "$BENCH/results"
[[ -s "$TAR" ]] || { say "FATAL: tar missing"; exit 1; }

say "=== RUG: extracting ./mags subtree into SLURM_TMPDIR ==="
"$TIMEBIN" -v tar xzf "$TAR" -C "$STAGE" ./mags
NGZ=$(find "$IN" -name "*.fa.gz" | wc -l)
say "extracted $NGZ .fa.gz"
[[ "$NGZ" -gt 0 ]] || { say "FATAL: no mags extracted"; exit 1; }

say "gunzip in place ($THREADS-way)..."
find "$IN" -name "*.fa.gz" | xargs -P "$THREADS" -n 50 gunzip
NFA=$(find "$IN" -name "*.fa" | wc -l)
say "decompressed $NFA .fa"

say "=== RUG CheckM2 predict ($NFA genomes) ==="
"$TIMEBIN" -v apptainer exec "$SIF" checkm2 predict \
    --threads "$THREADS" --input "$IN" -x fa \
    --output-directory "$OUT" --database_path "$DB" \
    --tmpdir "$STAGE" --force
rc=$?
[[ $rc -eq 0 && -s "$OUT/quality_report.tsv" ]] || { say "FATAL: CheckM2 rc=$rc"; exit 1; }
cp -f "$OUT/quality_report.tsv" "$BENCH/results/rug_quality_report.tsv"
cp -f "$OUT/checkm2.log" "$BENCH/results/rug_checkm2.log" 2>/dev/null || true
say "=== RUG DONE_OK: $(($(wc -l < "$BENCH/results/rug_quality_report.tsv")-1)) genomes scored ==="
