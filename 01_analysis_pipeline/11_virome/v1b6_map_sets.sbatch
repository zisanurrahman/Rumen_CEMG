#!/bin/bash
#SBATCH --job-name=v15_v1b6_map
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --array=1-107%40
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=10:00:00
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/v1b6_map_%A_%a.out
# Map each of the 107 libraries to the pooled vs2 and union catalogues with the v1e_map.sbatch recipe
# (full depth = c1_abundance.sh; 3 M pairs seqtk seed 42 = p2_depthnorm.sh; CoverM 0.7.0 contig, minimap2-sr, identity >= 0.90).
# The 3 M subsample is drawn once per library (same seed and input as v1e, so the same reads); its pair count is asserted
# equal to the v1e .subinfo.
set -euo pipefail
B=${PROJECT_DIR}
R=$B/revision_2026-11-18
META=$B/metadata/read_based_samples.tsv
SHIM=${WORK_DIR}/virome_cemg/bin
SIFC=${CONTAINER_DIR}/coverm_0.7.0.sif
TARGET=$(cat $B/coauthor_rev_2026-08/results/p2_target_depth.txt)
[ "$TARGET" = 3000000 ] || { echo "FATAL target $TARGET"; exit 1; }
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$META")
TYPE=$(echo "$LINE" | cut -f1); SID=$(echo "$LINE" | cut -f2); R1=$(echo "$LINE" | cut -f3); R2=$(echo "$LINE" | cut -f4)
for f in "$R1" "$R2"; do [ -f "$f" ] || { echo "FATAL missing $f"; exit 1; }; done
module load StdEnv/2023 seqtk/1.4 apptainer/1.3.5
export APPTAINER_CACHEDIR=${WORK_DIR}/.apptainer_cache_coverm TMPDIR=$SLURM_TMPDIR
cov(){ apptainer exec --bind "$SHIM/which:/usr/bin/which,/scratch,/lustre06,/project,$SLURM_TMPDIR" "$SIFC" coverm contig \
  --coupled "$1" "$2" --reference "$4" -p minimap2-sr --min-read-percent-identity 0.90 --min-covered-fraction 0 \
  -m rpkm covered_fraction count length --threads $SLURM_CPUS_PER_TASK --output-file "$3" > "$3.log" 2>&1; }
S1=$SLURM_TMPDIR/s1.fq.gz; S2=$SLURM_TMPDIR/s2.fq.gz
seqtk sample -s42 "$R1" $TARGET | gzip -1 > $S1
seqtk sample -s42 "$R2" $TARGET | gzip -1 > $S2
N1=$(( $(zcat $S1 | wc -l) / 4 )); N2=$(( $(zcat $S2 | wc -l) / 4 ))
[ "$N1" -eq "$N2" ] || { echo "FATAL mates $N1 $N2"; exit 1; }
AT=1; [ "$N1" -lt "$TARGET" ] && AT=0
V1E=$R/out/v1e_map/sub3M/$SID.subinfo
[ -f "$V1E" ] || { echo "FATAL no v1e subinfo $V1E"; exit 1; }
[ "$(cut -f3 $V1E)" = "$N1" ] || { echo "FATAL subsample pairs $N1 != v1e $(cut -f3 $V1E)"; exit 1; }
for SET in vs2 union; do
  REF=$R/out/v1c_$SET/harmonised_votu_catalogue.fasta; [ -f "$REF" ] || { echo "FATAL missing $REF"; exit 1; }
  OUT=$R/out/v1b6_map_$SET; mkdir -p $OUT/full $OUT/sub3M
  echo "$SID $TYPE $SET full $(date)"
  cov "$R1" "$R2" $OUT/full/$SID.tsv "$REF"
  echo "$SID $SET sub $N1 at_depth=$AT $(date)"
  cov $S1 $S2 $OUT/sub3M/$SID.tsv "$REF"
  printf '%s\t%s\t%s\t%s\n' "$SID" "$TYPE" "$N1" "$AT" > $OUT/sub3M/$SID.subinfo
  touch $OUT/$SID.done
done
echo DONE_OK
