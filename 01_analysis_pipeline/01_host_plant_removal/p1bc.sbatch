#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=0:30:00
#SBATCH --job-name=v15_p1bc
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
# Plant-reference check, steps 2-3 (relabelling and add-back) for five cows. The rerun C5 kreport
# must be identical to the earlier one.
set -euo pipefail
P=${PROJECT_DIR}
R=$P/revision_2026-11-18; K=${DB_DIR}/kraken_stages; T=$SLURM_TMPDIR
cmp $R/tables/T10_P1_C5_plantremoved_public.kreport $P/revision_2026-10-21/tables/T10_P1_C5_plantremoved_public.kreport && echo "BASELINE C5 kreport IDENTICAL"
md5sum $R/tables/T10_P1_C*_plantremoved_public.kreport $P/revision_2026-10-21/tables/T10_P1_C*_plantremoved_public.kreport
mkdir -p $T/public
tar -xf $K/public_stage_2026.tar -C $T --wildcards 'kraken_public_stage/taxonomy/*'
mv $T/kraken_public_stage/taxonomy/* $T/public/
module load StdEnv/2023 python/3.11 scipy-stack
python3 $R/scripts/p1b_relabel.py $T $R/tables
python3 $R/scripts/p1c_addback.py $P/revision_2026-10-21 $R/tables
echo ALL_DONE
