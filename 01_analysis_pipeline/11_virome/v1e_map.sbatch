#!/bin/bash
#SBATCH --job-name=v15_v1e_map
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --array=1-107%40
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=5:00:00
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/v1e_map_%A_%a.out
# Harmonised virome, step 4: map each of the 107 libraries to the harmonised catalogue, (a) full depth = c1_abundance.sh,
# (b) 3 M pairs seqtk seed 42 = p2_depthnorm.sh. CoverM 0.7.0 contig, minimap2-sr, read identity >= 0.90.
set -euo pipefail
B=${PROJECT_DIR}
R=$B/revision_2026-11-18
REF=$R/out/v1c_harmonised/harmonised_votu_catalogue.fasta
META=$B/metadata/read_based_samples.tsv
SHIM=${WORK_DIR}/virome_cemg/bin
SIFC=${CONTAINER_DIR}/coverm_0.7.0.sif
TARGET=$(cat $B/coauthor_rev_2026-08/results/p2_target_depth.txt)
[ "$TARGET" = 3000000 ] || { echo "FATAL target $TARGET"; exit 1; }
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$META")
TYPE=$(echo "$LINE" | cut -f1); SID=$(echo "$LINE" | cut -f2); R1=$(echo "$LINE" | cut -f3); R2=$(echo "$LINE" | cut -f4)
OUT=$R/out/v1e_map; mkdir -p $OUT/full $OUT/sub3M
[ -f $OUT/$SID.done ] && { echo "$SID done"; exit 0; }
for f in "$R1" "$R2" "$REF"; do [ -f "$f" ] || { echo "FATAL missing $f"; exit 1; }; done
module load StdEnv/2023 seqtk/1.4 apptainer/1.3.5
export APPTAINER_CACHEDIR=${WORK_DIR}/.apptainer_cache_coverm TMPDIR=$SLURM_TMPDIR
cov(){ apptainer exec --bind "$SHIM/which:/usr/bin/which,/scratch,/lustre06,/project,$SLURM_TMPDIR" "$SIFC" coverm contig \
  --coupled "$1" "$2" --reference "$REF" -p minimap2-sr --min-read-percent-identity 0.90 --min-covered-fraction 0 \
  -m rpkm covered_fraction count length --threads $SLURM_CPUS_PER_TASK --output-file "$3" > "$3.log" 2>&1; }
echo "$SID $TYPE full $(date)"
cov "$R1" "$R2" $OUT/full/$SID.tsv
S1=$SLURM_TMPDIR/s1.fq.gz; S2=$SLURM_TMPDIR/s2.fq.gz
seqtk sample -s42 "$R1" $TARGET | gzip -1 > $S1
seqtk sample -s42 "$R2" $TARGET | gzip -1 > $S2
N1=$(( $(zcat $S1 | wc -l) / 4 )); N2=$(( $(zcat $S2 | wc -l) / 4 ))
[ "$N1" -eq "$N2" ] || { echo "FATAL mates $N1 $N2"; exit 1; }
AT=1; [ "$N1" -lt "$TARGET" ] && AT=0
echo "$SID sub $N1 at_depth=$AT $(date)"
cov $S1 $S2 $OUT/sub3M/$SID.tsv
printf '%s\t%s\t%s\t%s\n' "$SID" "$TYPE" "$N1" "$AT" > $OUT/sub3M/$SID.subinfo
touch $OUT/$SID.done; echo DONE_OK
