#!/bin/bash
#SBATCH --job-name=v15_v1b1_vs2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=1-9
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%A_%a.out
# VirSorter2 with exactly the CEMG recipe (a3_vs2.sh): pinned vs2env.tar
# (py3.8 + sklearn 0.22.1 + numpy shim), --db-dir $VS2_DB, --min-length 1500, --use-conda-off, --keep-original-seq all,
# default groups and score cutoff. ARM=RF: the v1a RF filtered assemblies (C{n}_ prefix). ARM=CEMG: baseline control
# (must reproduce the published vs2_ids.txt) and source of per-contig scores. Also keeps the per-contig score files.
# usage: sbatch --job-name=v1b1_vs2_ARM v1b1_vs2.sbatch RF|CEMG
set -euo pipefail
ARM=$1
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
COW=C${SLURM_ARRAY_TASK_ID}
if [ "$ARM" = RF ]; then IN=$R/out/v1_rf_genomad/$COW/${COW}_min1500.fasta
elif [ "$ARM" = CEMG ]; then IN=$WORK/filtered/${COW}_min1500.fasta; PUB=$CEMG/virome_cemg/viral_id/$COW/vs2_ids.txt
else echo "FATAL arm $ARM"; exit 1; fi
OUTDIR=$R/out/v1b1_vs2_$ARM/$COW; mkdir -p "$OUTDIR"
[ -s "$IN" ] || { echo "FATAL missing $IN"; exit 1; }
ts(){ date "+%Y-%m-%d %H:%M:%S"; }
TH=$SLURM_CPUS_PER_TASK
tar -xf "$VS2_ENV_TARBALL" -C "$SLURM_TMPDIR"
VENV=$SLURM_TMPDIR/vs2_clean
[ -d "$VENV" ] || { echo "FATAL $VENV missing after untar"; exit 1; }
OLDPREFIX=$(head -1 "$VENV/bin/virsorter" | sed 's|^#!||; s|/bin/python.*||')
if [ -n "$OLDPREFIX" ] && [ "$OLDPREFIX" != "$VENV" ]; then
  set +e; find "$VENV/bin" "$VENV/etc" -type f -exec grep -lI "$OLDPREFIX" {} + > $SLURM_TMPDIR/fix.txt; set -e
  xargs -r sed -i "s|$OLDPREFIX|$VENV|g" < $SLURM_TMPDIR/fix.txt
  echo "prefix-fixed files: $(wc -l < $SLURM_TMPDIR/fix.txt)"
fi
export PATH="$VENV/bin:$PATH"
cat > "$VENV/lib/python3.8/site-packages/sitecustomize.py" << 'SCEOF'
try:
    import numpy as _np
    _np.float=float;_np.int=int;_np.bool=bool;_np.complex=complex;_np.object=object;_np.str=str
except Exception: pass
SCEOF
echo "[$(ts)] [$ARM $COW] $(virsorter --version 2>&1 | tail -1); sklearn $(python -c 'import sklearn;print(sklearn.__version__)')"
echo "VS2_DB=$VS2_DB"; ls "$VS2_DB/group"
W=$SLURM_TMPDIR/vs2_${COW}
echo "[$(ts)] [$ARM $COW] RUN VS2 ($(grep -c '^>' "$IN") seqs)"
CMD="virsorter run -i $IN -w $W --db-dir $VS2_DB -j $TH --min-length 1500 --use-conda-off --keep-original-seq all"
echo "COMMAND: $CMD"
rc=0; $CMD > "$OUTDIR/vs2.log" 2>&1 || rc=$?
echo "[$(ts)] [$ARM $COW] virsorter exit=$rc"
[ "$rc" -eq 0 ] && [ -f "$W/final-viral-score.tsv" ] || { tail -30 "$OUTDIR/vs2.log"; echo "FATAL ${ARM}_${COW}_VS2_FAILED"; exit 1; }
cp "$W/final-viral-score.tsv" "$OUTDIR/vs2_score.tsv"
cp "$W/config.yaml" "$OUTDIR/vs2_config.yaml"
grep '>' "$W/final-viral-combined.fa" | sed 's/^>//; s/||.*$//' | sort -u > "$OUTDIR/vs2_ids.txt"
( cd "$W"; find . -maxdepth 3 -type f \( -name '*.clf' -o -name '*.tsv' \) -size -800M | sort > "$OUTDIR/scorefiles.list"; tar -czf "$OUTDIR/vs2_scorefiles.tar.gz" -T "$OUTDIR/scorefiles.list" )
echo "[$(ts)] [$ARM $COW] VS2 positive contigs=$(wc -l < "$OUTDIR/vs2_ids.txt"); score files kept: $(wc -l < $OUTDIR/scorefiles.list)"
if [ "$ARM" = CEMG ]; then
  if cmp -s "$OUTDIR/vs2_ids.txt" "$PUB"; then echo "CONTROL $COW vs2_ids IDENTICAL to published (n=$(wc -l < $PUB))"
  else echo "CONTROL $COW vs2_ids DIFFER new=$(wc -l < $OUTDIR/vs2_ids.txt) published=$(wc -l < $PUB) common=$(comm -12 $OUTDIR/vs2_ids.txt <(sort -u $PUB) | wc -l)"; fi
fi
touch "$OUTDIR/.vs2_done"; echo DONE_OK
