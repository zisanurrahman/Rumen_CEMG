#!/bin/bash
#SBATCH --job-name=cemg_census
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --output=${PROJECT_DIR}/coauthor_rev_2026-08/logs/p3_census_%j.log
# Anaerobic-feasibility census of the initial (pre-refill) gapseq models.
# Diagnostic only: quantifies how many models were aerobically gap-filled, which motivates the
# anaerobic re-fill (p3_refill.sh). Runs as a batch job because multi-process cobra runs are not
# allowed on the login nodes.
set -uo pipefail
${FBA_VENV}/bin/python3 -u ${PROJECT_DIR}/coauthor_rev_2026-08/scripts/p3_o2census.py
