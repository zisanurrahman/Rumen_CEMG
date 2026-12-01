#!/bin/bash
#SBATCH --job-name=vcemg_a3vs2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=1-9
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/a3_vs2_%a.out
# STAGE A3 - VirSorter2 (confirmation caller) per cow, using the pinned vs2env.tar
# (py3.8 + sklearn 0.22.1 + numpy-compat sitecustomize). --use-conda-off --min-length 1500.
set -uo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
COW=C${SLURM_ARRAY_TASK_ID}
IN=$WORK/filtered/${COW}_min1500.fasta
OUTDIR=$WORK/viral_id/$COW; mkdir -p "$OUTDIR"
ts(){ date "+%Y-%m-%d %H:%M:%S"; }
[ -f "$OUTDIR/.vs2_done" ] && { echo "[$COW] vs2 already done"; exit 0; }
[ -f "$IN" ] || { echo "FATAL missing $IN"; exit 1; }
TH=${SLURM_CPUS_PER_TASK:-16}
EXDIR=${SLURM_TMPDIR:-/tmp}
echo "[$(ts)] [$COW] extracting VS2 env"
tar -xf "$VS2_ENV_TARBALL" -C "$EXDIR"
VENV=$EXDIR/vs2_clean
[ -d "$VENV" ] || { echo "ERROR: $VENV missing after untar"; exit 1; }
OLDPREFIX=$(head -1 "$VENV/bin/virsorter" 2>/dev/null | sed 's|^#!||; s|/bin/python.*||')
if [ -n "$OLDPREFIX" ] && [ "$OLDPREFIX" != "$VENV" ]; then
  grep -rIl "$OLDPREFIX" "$VENV/bin" "$VENV/etc" 2>/dev/null | xargs -r sed -i "s|$OLDPREFIX|$VENV|g" 2>/dev/null || true
fi
export PATH="$VENV/bin:$PATH"
cat > "$VENV/lib/python3.8/site-packages/sitecustomize.py" << 'SCEOF'
try:
    import numpy as _np
    _np.float=float;_np.int=int;_np.bool=bool;_np.complex=complex;_np.object=object;_np.str=str
except Exception: pass
SCEOF
echo "[$(ts)] [$COW] $(virsorter --version 2>&1 | tail -1)"
W=$SLURM_TMPDIR/vs2_${COW}; rm -rf "$W"
echo "[$(ts)] [$COW] RUN VS2 ($(grep -c '^>' "$IN") seqs)"
rc=0
virsorter run -i "$IN" -w "$W" --db-dir "$VS2_DB" -j "$TH" --min-length 1500 \
  --use-conda-off --keep-original-seq all > "$OUTDIR/vs2.log" 2>&1 || rc=$?
echo "[$(ts)] [$COW] virsorter exit=$rc"
if [ -f "$W/final-viral-score.tsv" ]; then
  cp "$W/final-viral-score.tsv" "$OUTDIR/vs2_score.tsv"
  grep '>' "$W/final-viral-combined.fa" 2>/dev/null | sed 's/^>//; s/||.*$//' | sort -u > "$OUTDIR/vs2_ids.txt" || : > "$OUTDIR/vs2_ids.txt"
  echo "[$(ts)] [$COW] VS2 positive contigs=$(wc -l < "$OUTDIR/vs2_ids.txt")"
  touch "$OUTDIR/.vs2_done"
else
  echo "[$(ts)] [$COW] no final-viral-score.tsv (rc=$rc); tail:"; tail -20 "$OUTDIR/vs2.log"
  : > "$OUTDIR/vs2_ids.txt"; : > "$OUTDIR/vs2_score.tsv"
  if [ $rc -eq 0 ]; then touch "$OUTDIR/.vs2_done"; echo "[$COW] 0 viral, marked done"; else echo "${COW}_VS2_FAILED"; exit $rc; fi
fi
