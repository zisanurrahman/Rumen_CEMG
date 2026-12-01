#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --job-name=cemg_a2_but
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=${WORK_DIR}/cemg_a2_vfa/a10_but_diamond.%j.log
set -euo pipefail
module load StdEnv/2023 diamond/2.1.11
O=${WORK_DIR}/cemg_a2_vfa
B=${PROJECT_DIR}/results/annotation/bakta
diamond version
diamond makedb --in $O/but_refs_and_competitors.faa -d $O/but_refs --quiet
: > $O/but_hits.tsv
n=0
while read g; do
  f=$B/$g/$g.faa
  test -s $f || { echo "MISSING $f"; exit 1; }
  diamond blastp -q $f -d $O/but_refs.dmnd --sensitive -e 1e-10 -k 5 -p 4 --quiet \
    -f 6 qseqid sseqid pident length qlen slen evalue bitscore \
    | awk -v g=$g 'BEGIN{OFS="\t"}{print g,$0}' >> $O/but_hits.tsv
  n=$((n+1))
done < $O/genomes.txt
echo "genomes searched: $n"
wc -l $O/but_hits.tsv
gzip -f $O/but_hits.tsv
md5sum $O/but_hits.tsv.gz $O/but_refs_and_competitors.faa
echo DONE
