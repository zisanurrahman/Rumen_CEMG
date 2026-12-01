#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=8:00:00
#SBATCH --job-name=dualDB_compile
#SBATCH --output=${PROJECT_DIR}/logs/%x_%j.out
# Read-level dual-DB merge (custom precedence) for ALL samples + compile genus/species tables (CEMG vs RF).
set -uo pipefail
PROJ=${PROJECT_DIR}
C=$PROJ/results/read_based/taxonomy/custom
P=$PROJ/results/read_based/taxonomy/pluspfp
M=$PROJ/results/read_based/taxonomy/merged; mkdir -p $M
SHEET=$PROJ/metadata/read_based_samples.tsv
# Phase 1: per-read merge per sample (awk; custom precedence) -> merged taxid counts
while IFS=$'\t' read -r TYPE SID R1 R2; do
  [ -s "$C/$SID.kraken" ] && [ -s "$P/$SID.kraken" ] || { echo "skip $SID (missing kraken)"; continue; }
  [ -s "$M/$SID.merged.taxcounts" ] && continue
  paste "$C/$SID.kraken" "$P/$SID.kraken" | awk -F"\t" -v sid="$SID" -v typ="$TYPE" '
    { if($1=="C"){tax=$3;s="c"} else if($6=="C"){tax=$8;s="p"} else {tax=0;s="u"}
      tot++; if(tax!=0){cl++;cnt[tax]++;if(s=="c")cu++;else pu++} }
    END{ printf "%s\t%s\t%d\t%d\t%.3f\t%d\t%d\n",sid,typ,tot,cl,100*cl/tot,cu,pu > "'$M'/"sid".merged.summary"
         for(t in cnt) print t"\t"cnt[t] }' > "$M/$SID.merged.taxcounts"
  echo "merged $SID: $(cat $M/$SID.merged.summary)"
done < $SHEET
# Phase 2: rollup to genus/species + compile matrices
module load StdEnv/2023 python/3.11 2>/dev/null || module load python 2>/dev/null
python3 $PROJ/scripts/14c_compile.py
echo "=== DUALDB_COMPILE_DONE ==="
