#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --job-name=cemg_rev_r1
#SBATCH --output=${PROJECT_DIR}/revision_2026-10-21/logs/%x_%j.out
# Export per-sample taxon count tables under two labellings (r1_export_labels.py).
set -euo pipefail
R=${PROJECT_DIR}/revision_2026-10-21
K=${DB_DIR}/kraken_stages
T=$SLURM_TMPDIR
mkdir -p $T/build $T/public
tar -xf $K/build_stage_2026.tar -C $T --wildcards 'kraken_build_stage/taxonomy/*'
tar -xf $K/public_stage_2026.tar -C $T --wildcards 'kraken_public_stage/taxonomy/*'
mv $T/kraken_build_stage/taxonomy/* $T/build/; mv $T/kraken_public_stage/taxonomy/* $T/public/
module load StdEnv/2023 python/3.11 scipy-stack/2024a
python3 $R/scripts/r1_export_labels.py $T $R/tables
gzip -f $R/tables/R1_public_labels_long.tsv $R/tables/R1_merged_genus_long.tsv
ls -l $R/tables
echo ALL_DONE
