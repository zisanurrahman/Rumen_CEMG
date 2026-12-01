#!/bin/bash
#SBATCH --job-name=ann_collect
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=3:00:00
#SBATCH --output=${PROJECT_DIR}/results/annotation/logs/collect_%j.out
#SBATCH --error=${PROJECT_DIR}/results/annotation/logs/collect_%j.err
# HPC collector - runs once all 3 stages reach STAGE_DONE (triggered by the
# last sweeper). Rebuilds the manifest (backfills Bakta tRNA/rRNA + GTDB taxonomy),
# assembles the HPC-side feature tables + pathway-completeness matrix, and
# writes hpc_annotation_DONE (the lab driver watches stage markers separately).
set -uo pipefail
source "${PROJECT_DIR}/scripts/ann_setup.sh"
cd "${PROJECT}"
echo "[$(date '+%F %T')] collector start"

# 1) rebuild manifest (now with Bakta tRNA/rRNA + GTDB taxonomy)
python3 scripts/ann_00_build_manifest.py 2>&1 || echo "WARN manifest rebuild issue"

# 2) assemble HPC feature tables + pathway matrix
if [[ -f scripts/ann_assemble_hpc.py ]]; then
  python3 scripts/ann_assemble_hpc.py 2>&1 || echo "WARN hpc assembler issue"
else
  echo "NOTE: ann_assemble_hpc.py not present — skipping feature assembly"
fi

# 3) per-stage done counts for the report
for s in bakta antismash mpc; do
  n=$(ls "${MARKERS}/${s}."*.done 2>/dev/null | wc -l)
  echo "stage ${s}: ${n}/412 genomes done"
done > "${ANN}/logs/stage_counts.txt"
cat "${ANN}/logs/stage_counts.txt"

# 4) final marker + report
{
  echo "hpc_annotation_DONE $(date '+%F %T')"
  cat "${ANN}/logs/stage_counts.txt"
} > "${ANN}/hpc_annotation_DONE"
echo "[$(date '+%F %T')] collector done -> hpc_annotation_DONE written"
