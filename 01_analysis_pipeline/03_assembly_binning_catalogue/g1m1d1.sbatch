#!/bin/bash
#SBATCH --job-name=v15_g1m1d1
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=1:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
set -euo pipefail
module load python/3.11
python3 ${PROJECT_DIR}/revision_2026-11-18/scripts/g1m1d1_compute.py
