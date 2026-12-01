#!/bin/bash
#SBATCH --job-name=cemg_fba
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --output=${PROJECT_DIR}/coauthor_rev_2026-08/logs/p3_fba_%j.log
# FBA over the frozen, anaerobically re-filled GEMs.
# Only genomes with a completed re-fill are scored; the worker skips any genome
# whose p3_models_anaerobic/<gid>/.done is absent, so a partial re-fill degrades to
# fewer genomes rather than to silently loading the WRONG (initial, aerobic) models.
set -uo pipefail
W=${PROJECT_DIR}/coauthor_rev_2026-08
N=$(ls -d "$W"/p3_models_anaerobic/*/.done 2>/dev/null | wc -l)
echo "re-filled models available: $N / 412"
if [ "$N" -lt 412 ]; then
  echo "WARNING: re-fill incomplete ($N/412). Scoring only what exists; re-run this job"
  echo "         after the re-fill finishes -- the worker is resumable (skips existing JSON)."
fi
[ "$N" -gt 0 ] || { echo "FATAL: no re-filled models"; exit 1; }
mkdir -p "$W/p3_fba"
${FBA_VENV}/bin/python3 -u "$W/scripts/p3_fba_worker.py" \
  "$W/results/p3_manifest_all412.txt" "$W/p3_fba" "${SLURM_CPUS_PER_TASK:-32}"
RC=$?
echo "worker exit=$RC"
echo "JSONs written: $(ls "$W"/p3_fba/*.json 2>/dev/null | wc -l)"
exit $RC
