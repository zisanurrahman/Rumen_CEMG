#!/bin/bash
#SBATCH --job-name=v15_v1i_hostE
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=0:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
set -euo pipefail
module load python/3.11
python3 ${PROJECT_DIR}/revision_2026-11-18/scripts/v1i_host_panelE.py
