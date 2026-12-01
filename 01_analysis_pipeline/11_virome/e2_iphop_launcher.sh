#!/bin/bash
#SBATCH --job-name=vcemg_e2launch
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/e2_iphop_launcher.out
# Launcher - after B: extract CEMG-only vOTUs, chunk, submit the 249G iPHoP array (gentle: %2).
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
module load seqkit/2.5.1
HOUT=$WORK/host/iphop; mkdir -p "$HOUT/chunks"
MEMB=$WORK/combined/combined_votu_membership.tsv
CAT=$WORK/combined/combined_votu_catalogue.fasta
[ -f "$MEMB" ] || { echo "FATAL missing membership"; exit 1; }

# CEMG-only vOTU ids (new sequences needing host calls)
awk -F'\t' '$2=="CEMG-only"{print $1}' "$MEMB" > "$HOUT/cemg_only_ids.txt"
N=$(wc -l < "$HOUT/cemg_only_ids.txt")
echo "CEMG-only vOTUs for iphop: $N"
[ "$N" -gt 0 ] || { echo "no CEMG-only vOTUs; skipping iphop"; touch "$HOUT/.launched_none"; exit 0; }
seqkit grep -f "$HOUT/cemg_only_ids.txt" "$CAT" -o "$HOUT/cemg_only.fasta"

# chunk: ~1500 seqs/chunk, cap 4 chunks (limits load on the shared 249G memory pool)
NCH=$(( (N + 1499) / 1500 )); [ "$NCH" -lt 1 ] && NCH=1; [ "$NCH" -gt 4 ] && NCH=4
echo "splitting into $NCH chunks"
seqkit split2 -p "$NCH" -O "$HOUT/split" "$HOUT/cemg_only.fasta" >/dev/null 2>&1
i=1
for f in "$HOUT/split"/*.fasta "$HOUT/split"/*.fa; do
  [ -f "$f" ] || continue
  cp "$f" "$HOUT/chunks/chunk_${i}.fasta"; i=$((i+1))
done
NCH=$((i-1))
echo "prepared $NCH chunk files"
JID=$(sbatch --parsable --array=1-${NCH}%2 $WORK/scripts/e2_iphop_predict.sh)
echo "submitted iphop array: $JID (1-${NCH}%2)"
echo "$JID" > "$WORK/logs/iphop_array_jobid.txt"
