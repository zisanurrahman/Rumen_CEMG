#!/bin/bash
#SBATCH --job-name=v15_p2_v1c
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=1:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
# Run p2_v1c_mediumplus.py for the three caller sets (same code path).
set -euo pipefail
module load python/3.11 scipy-stack
for S in genomad vs2 union; do echo "===== $S"; python3 ${PROJECT_DIR}/revision_2026-11-18/scripts/p2_v1c_mediumplus.py $S; done
