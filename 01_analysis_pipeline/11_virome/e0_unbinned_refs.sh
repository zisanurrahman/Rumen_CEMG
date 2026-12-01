#!/bin/bash
#SBATCH --job-name=vcemg_e0refs
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/e0_unbinned_refs.out
# STAGE E-refs (unbinned) - extend the CEMG custom host DB with the 8,489 unbinned >=10kb contigs:
# MinCED CRISPR spacers + geNomad proviruses. Spacers/proviruses of the 412 representatives come from the
# earlier reference build. No isolate genomes are used.
set -uo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/host/refs; mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "already done"; exit 0; }
MINCED=$ENVS/env_crispr/bin/minced
UNB=$CEMG_UNBINNED
NCPU=$SLURM_CPUS_PER_TASK
module load java/17.0.6 seqkit/2.5.1
W=$SLURM_TMPDIR/e0; mkdir -p "$W"

echo "=== MinCED on unbinned contigs ($(grep -c '>' "$UNB") contigs) ==="
$MINCED -spacers "$UNB" "$W/unb.txt" "$W/unb.gff" > "$OUT/minced.log" 2>&1 || echo "minced rc=$?"
if [ -s "$W/unb_spacers.fa" ]; then
  sed 's/^>/>unbinned__/' "$W/unb_spacers.fa" > "$OUT/cemg_unbinned_spacers.fasta"
else
  : > "$OUT/cemg_unbinned_spacers.fasta"
fi
echo "unbinned spacers: $(grep -c '>' "$OUT/cemg_unbinned_spacers.fasta")"

echo "=== geNomad on unbinned contigs (proviruses) ==="
( set +u; source $ENVS/env_genomad/bin/activate; set -u
  genomad end-to-end --cleanup --threads $NCPU "$UNB" "$W/g" "$GENOMAD_DB" > "$OUT/genomad.log" 2>&1 )
PFX=$(basename "$UNB"); PFX=${PFX%.*}
VFNA="$W/g/${PFX}_summary/${PFX}_virus.fna"
if [ -s "$VFNA" ]; then
# If no provirus is found on the unbinned contigs, prophages.fasta stays empty: free viruses must not
# be used as prophage host references (they would self-hit the vOTU catalogue).
  seqkit grep -nrp 'provirus' "$VFNA" > "$OUT/cemg_unbinned_prophages.fasta" 2>/dev/null || : > "$OUT/cemg_unbinned_prophages.fasta"
  if [ ! -s "$OUT/cemg_unbinned_prophages.fasta" ]; then
    echo "NOTE: no 'provirus' sequences among $(grep -c '>' "$VFNA") geNomad viral contigs — "
    echo "      unbinned prophage ref set is legitimately EMPTY (not falling back to free viruses)"
  fi
else
  : > "$OUT/cemg_unbinned_prophages.fasta"
fi
echo "unbinned prophages: $(grep -c '>' "$OUT/cemg_unbinned_prophages.fasta")"
touch "$OUT/.done"
