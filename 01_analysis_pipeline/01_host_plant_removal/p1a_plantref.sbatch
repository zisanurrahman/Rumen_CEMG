#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --array=0-2
#SBATCH --job-name=v15_p1a_plant
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%A_%a.out
# Plant-reference exposure check for C5, C6 and C7 (C5 is a baseline control that must reproduce its earlier kreport).
# Re-runs 02_rf_dehost.sh stages 1+2 exactly as published (same indexes, minimap2 2.28, samtools 1.18, -f 12 -F 256),
# keeps the plant-removed pairs in $SLURM_TMPDIR only, asserts the retained count equals the published value, and
# classifies the removed pairs with kraken2_public_rumen (Kraken2 2.1.1, --confidence 0.1). Writes only small tables
# to the tables directory. No reads are kept.
set -euo pipefail
COWS=(C6 C7 C5); PRE=(RFS2_C6 RFS2_C7 RFS1_C5)
COW=${COWS[$SLURM_ARRAY_TASK_ID]}; RFP=${PRE[$SLURM_ARRAY_TASK_ID]}
P=${PROJECT_DIR}
R=$P/revision_2026-11-18
READS=${READS_DIR}
BOV=${DB_DIR}/bovine/bovine.mmi
PLANT=${DB_DIR}/plant_feed/plant_feed.mmi
KDB=${DB_DIR}/kraken2_public_rumen
R1=$READS/${RFP}_QC_trimmed_R1.fastq.gz; R2=$READS/${RFP}_QC_trimmed_R2.fastq.gz
T=$SLURM_TMPDIR/p1_$COW; mkdir -p $T
PUB=$(awk -F': ' '/^Retained pairs/{split($2,a," "); print a[1]}' $P/results/host_removed/$COW/host_removal_stats.txt)
PUBTOT=$(awk -F': ' '/^Total input pairs/{print $2}' $P/results/host_removed/$COW/host_removal_stats.txt | tr -d ' ')
PUBBOV=$(awk -F': ' '/^Bovine pairs removed/{split($2,a," "); print a[1]}' $P/results/host_removed/$COW/host_removal_stats.txt)
echo "[$(date +%T)] $COW published total=$PUBTOT bovine_removed=$PUBBOV retained=$PUB"
module load StdEnv/2023 minimap2/2.28 samtools/1.18
# stage 1 (as published)
minimap2 -ax sr -t 32 $BOV $R1 $R2 2> $T/s1.err | samtools fastq -f 12 -F 256 -1 $T/bc_R1.fq -2 $T/bc_R2.fq -0 /dev/null -s /dev/null -
BC=$(( $(wc -l < $T/bc_R1.fq) / 4 ))
echo "[$(date +%T)] stage1 bovine-clean pairs=$BC (removed $((PUBTOT-BC)); published removed $PUBBOV)"
# stage 2 (as published), SAM kept once as BAM on local disk so both sets come from the same alignment
minimap2 -ax sr -t 32 --split-prefix $T/plant_split $PLANT $T/bc_R1.fq $T/bc_R2.fq 2> $T/s2.err | samtools view -b -o $T/plant.bam -
rm -f $T/bc_R1.fq $T/bc_R2.fq
samtools fastq -f 12 -F 256 -1 $T/ret_R1.fq -2 $T/ret_R2.fq -0 /dev/null -s /dev/null $T/plant.bam
RET=$(( $(wc -l < $T/ret_R1.fq) / 4 )); rm -f $T/ret_R1.fq $T/ret_R2.fq
echo "[$(date +%T)] stage2 retained pairs=$RET published=$PUB"
[ "$RET" -eq "$PUB" ] || { echo "REPRODUCTION FAILED: retained $RET != published $PUB"; exit 2; }
# plant-removed pairs: primary records where the pair is not both-unmapped
samtools fastq -G 12 -F 0x900 -1 $T/rm_R1.fq -2 $T/rm_R2.fq -0 /dev/null -s $T/rm_single.fq $T/plant.bam
RM=$(( $(wc -l < $T/rm_R1.fq) / 4 )); SG=$(( $(wc -l < $T/rm_single.fq) / 4 ))
echo "[$(date +%T)] plant-removed pairs=$RM (bovine-clean $BC - retained $RET = $((BC-RET))); singletons=$SG"
[ "$RM" -eq "$((BC-RET))" ] || { echo "REMOVED COUNT MISMATCH"; exit 3; }
rm -f $T/plant.bam
module purge; module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1
kraken2 --db $KDB --threads 32 --paired --confidence 0.1 --report $R/tables/T10_P1_${COW}_plantremoved_public.kreport --output - $T/rm_R1.fq $T/rm_R2.fq 2> $T/k.err
cat $T/k.err
printf "cow\tinput_pairs\tbovine_removed\tbovine_clean\tplant_removed\tretained\tpublished_retained\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $COW $PUBTOT $((PUBTOT-BC)) $BC $RM $RET $PUB > $R/tables/T10_P1_${COW}_counts.tsv
echo "[$(date +%T)] ALL_DONE $COW"
