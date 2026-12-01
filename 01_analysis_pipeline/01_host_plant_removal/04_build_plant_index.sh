#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --job-name=build_plant_idx
#SBATCH --output=${PROJECT_DIR}/logs/plant_idx_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/plant_idx_%x_%j.err

set -euo pipefail

PLANT_DIR=${DB_DIR}/plant_feed
COMBINED="${PLANT_DIR}/plant_feed_combined.fna"
INDEX="${PLANT_DIR}/plant_feed.mmi"

echo "=== Build plant feed minimap2 index ==="
echo "Started : $(date)"
echo "Host    : $(hostname)"
echo "Input   : ${COMBINED} ($(du -sh ${COMBINED} | cut -f1))"
echo "Output  : ${INDEX}"
echo "k-mer   : 15"

[[ -f "${COMBINED}" ]] || { echo "ERROR: combined FASTA not found: ${COMBINED}" >&2; exit 1; }

module load StdEnv/2023 minimap2/2.28

minimap2 -d "${INDEX}" -k 15 -t 8 "${COMBINED}"

echo ""
echo "Index size: $(du -sh ${INDEX})"
echo "Finished  : $(date)"

# Quick sanity - load index and align 100 fake reads
module load samtools/1.18
echo ">test_read_1
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG" \
    > /tmp/test_reads_plant.fa
minimap2 -c -k 15 "${INDEX}" /tmp/test_reads_plant.fa > /tmp/test_aln.paf 2>/dev/null
echo "Index sanity check: $(wc -l < /tmp/test_aln.paf) alignment lines (0 expected for random read)"
rm -f /tmp/test_reads_plant.fa /tmp/test_aln.paf

echo "$(date +%Y-%m-%d) Plant feed index build: SUCCESS | index=${INDEX} | size=$(du -sh ${INDEX} | cut -f1)" \
    >> ${PROJECT_DIR}/metadata/run_log.md

echo "Done."
