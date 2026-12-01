#!/bin/bash
#SBATCH --job-name=cemg_refill
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --array=1-412%25
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=${PROJECT_DIR}/coauthor_rev_2026-08/logs/p3_refill_%A_%a.log
# Anaerobic gapseq re-fill of the 412 CEMG GEMs.
#
# Why: the initial gapseq run gap-filled each genome on gapseq's own predicted medium, which
# contains O2 for a large minority of genomes. Those models cannot grow once O2 is withdrawn,
# because gap-filling never had to close the redox balance anaerobically.
#
# Design: gap-fill once on a single defined rumen base medium,
# then freeze. A per-genome predicted medium is neither single nor defined.
#
# Medium = medium_anaerobic_v2.csv: no O2 and no terminal electron acceptor, but
# sulfate and Fe3+ retained at TRACE (0.1) -- removing them outright breaks biomass
# for models whose biomass draws sulfate directly (biomass that needs sulfate).
#
# The expensive pathway BLAST is not repeated: the initial run's -all-Reactions.tbl,
# -all-Pathways.tbl and -Transporter.tbl are reused, so this is draft -> fill only.
set -uo pipefail
BASE=${PROJECT_DIR}
WORK=$BASE/coauthor_rev_2026-08
GAPSEQ=$BASE/results/annotation/gapseq
MEDIUM=${MEDIUM_DIR}/medium_anaerobic_v2.csv
SIF=${CONTAINER_DIR}/gapseq_2.1.0.sif
N=$SLURM_ARRAY_TASK_ID
GID=$(sed -n "${N}p" "$WORK/results/p3_manifest_all412.txt")
[ -n "$GID" ] || { echo "FATAL no gid at line $N"; exit 1; }
OUT=$WORK/p3_models_anaerobic/$GID
[ -f "$OUT/.done" ] && { echo "$GID already done"; exit 0; }

module load StdEnv/2023 2>/dev/null
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
# Fail early if apptainer cannot be resolved. `module load` alone is not enough: the module tree
# lives on CVMFS, so fall back to the CVMFS absolute path, then to a node-local install.
APPTAINER=$(command -v apptainer 2>/dev/null)
if [ -z "$APPTAINER" ]; then
  for cand in \
    apptainer \
    /opt/software/apptainer-1.1.8/bin/apptainer \
    /opt/software/apptainer-1.1/bin/apptainer; do
    [ -x "$cand" ] && { APPTAINER=$cand; break; }
  done
fi
[ -n "$APPTAINER" ] || { echo "FATAL: apptainer unavailable (module + all fallbacks) on $(hostname)"; exit 1; }
echo "using apptainer: $APPTAINER"
export APPTAINER_BINDPATH="$SLURM_TMPDIR,/scratch,/project,/lustre06"
GS="$APPTAINER exec --bind /etc/pki --bind /etc/ssl $SIF gapseq"

RXN=$GAPSEQ/$GID/$GID-all-Reactions.tbl
PWY=$GAPSEQ/$GID/$GID-all-Pathways.tbl
TR=$GAPSEQ/$GID/$GID-Transporter.tbl
for f in "$RXN" "$PWY" "$TR" "$MEDIUM"; do [ -f "$f" ] || { echo "FATAL missing $f"; exit 1; }; done

T=$SLURM_TMPDIR/$GID; rm -rf "$T"; mkdir -p "$T"; cd "$T"
cp "$RXN" "$PWY" "$TR" .

echo "=== [$GID] draft $(date +%T) ==="
$GS draft -r "$GID-all-Reactions.tbl" -t "$GID-Transporter.tbl" -p "$GID-all-Pathways.tbl" \
          -b auto -n "$GID" -f . > draft.log 2>&1
[ -f "$GID-draft.RDS" ] || { echo "draft FAILED"; tail -30 draft.log; exit 1; }

echo "=== [$GID] fill (anaerobic v2) $(date +%T) ==="
$GS fill -m "$GID-draft.RDS" -n "$MEDIUM" -f . > fill.log 2>&1
rc=$?

mkdir -p "$OUT"
cp "$GID.xml" "$OUT/" 2>/dev/null            # M-gap  (frozen, anaerobically filled)
cp "$GID-draft.xml" "$OUT/" 2>/dev/null      # M-evid (no gap-filling)
cp draft.log fill.log "$OUT/" 2>/dev/null
if [ -s "$OUT/$GID.xml" ]; then
  date > "$OUT/.done"
  echo "=== $GID OK ($(stat -c %s "$OUT/$GID.xml") bytes) ==="
else
  echo "=== $GID FAILED (fill rc=$rc) ==="; tail -20 fill.log; exit 1
fi
