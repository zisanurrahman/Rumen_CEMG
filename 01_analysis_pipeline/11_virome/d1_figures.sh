#!/bin/bash
#SBATCH --job-name=vcemg_d1figs
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/d1_figures.out
# STAGE C-aggregate + STAGE D - build vOTU x 107 abundance/detection matrix, then H1/H2 figures.
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
module load scipy-stack/2024a
ABD=$WORK/abundance; DEL=$WORK/deliverables; mkdir -p "$DEL"

echo "=== aggregating 107 per-sample coverm -> matrices ==="
python3 $WORK/scripts/build_abundance107.py \
  --meta "$META107" --covermdir "$ABD/coverm" \
  --membership "$WORK/combined/combined_votu_membership.tsv" \
  --out_rpkm "$ABD/votu_abundance_matrix.tsv" \
  --out_det  "$ABD/votu_detection_matrix.tsv" \
  --out_meta "$ABD/sample_metadata.tsv" \
  --summary  "$ABD/STAGE_C_SUMMARY.txt"

echo "=== H1/H2 figures ==="
python3 $WORK/scripts/stage_d_figures.py \
  --rpkm "$ABD/votu_abundance_matrix.tsv" \
  --det  "$ABD/votu_detection_matrix.tsv" \
  --meta "$ABD/sample_metadata.tsv" \
  --outdir "$DEL" \
  --summary "$DEL/STAGE_D_SUMMARY.txt"
# copy matrices into deliverables namespace too
cp "$ABD/votu_abundance_matrix.tsv" "$DEL/votu_abundance_matrix.tsv"
echo "=== STAGE C+D DONE ==="
