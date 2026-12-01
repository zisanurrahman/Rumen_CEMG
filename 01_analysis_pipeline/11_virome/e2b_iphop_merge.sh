#!/bin/bash
#SBATCH --job-name=vcemg_e2merge
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=0:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/e2b_iphop_merge.out
# Merge the per-chunk iPHoP genus predictions into iphop/iphop_genus_merged.csv, which
# e1_crispr_prophage.sh reads for the tier-2 hosts.
# Run AFTER the e2_iphop_predict array completes and BEFORE e1_crispr_prophage.sh.
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env

HOUT=$WORK/host/iphop
OUTF=$HOUT/iphop_genus_merged.csv
GOUTF=$HOUT/iphop_genome_merged.csv

[ -d "$HOUT" ] || { echo "FATAL: no iPHoP output dir $HOUT"; exit 1; }

FIRST=1; : > "$OUTF"
GFIRST=1; : > "$GOUTF"
NCH=0; NMISS=0
for d in "$HOUT"/chunk_*/; do
  [ -d "$d" ] || continue
  f=$d/Host_prediction_to_genus_m90.csv
  if [ ! -s "$f" ]; then
    echo "  WARN: no genus prediction in $d"
    NMISS=$((NMISS+1)); continue
  fi
  if [ "$FIRST" -eq 1 ]; then cat "$f" > "$OUTF"; FIRST=0; else tail -n +2 "$f" >> "$OUTF"; fi
  NCH=$((NCH+1))
  g=$d/Host_prediction_to_genome_m90.csv
  [ -s "$g" ] || continue
  if [ "$GFIRST" -eq 1 ]; then cat "$g" > "$GOUTF"; GFIRST=0; else tail -n +2 "$g" >> "$GOUTF"; fi
done

echo "chunks merged: $NCH  (chunks with no genus output: $NMISS)"

# an empty merge is a failure, not a valid empty result - it is
# exactly what the missing-script bug looked like from downstream.
if [ "$NCH" -eq 0 ] || [ ! -s "$OUTF" ]; then
  echo "FATAL: merged 0 iPHoP chunks — $OUTF is empty. Tier-2 hosts would be silently"
  echo "       dropped by e1_crispr_prophage.sh. Check the e2_iphop_predict array."
  exit 1
fi

echo "iphop genus predictions:  $(( $(wc -l < "$OUTF") - 1 ))"
echo "iphop genome predictions: $([ -s "$GOUTF" ] && echo $(( $(wc -l < "$GOUTF") - 1 )) || echo 0)"
echo "distinct vOTUs with an iphop host: $(tail -n +2 "$OUTF" | cut -d, -f1 | sort -u | wc -l)"
echo "wrote $OUTF"
