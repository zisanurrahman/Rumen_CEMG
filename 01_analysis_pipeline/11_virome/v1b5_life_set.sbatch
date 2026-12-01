#!/bin/bash
#SBATCH --job-name=v15_v1b5_life
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/%x_%j.out
# BACPHLIP on CheckV >= Medium pooled reps of caller set SET (vs2|union), per-record wrapper
# (= f2b_lifestyle_mediumplus.sh recipe; the BACPHLIP block of v1d_tax_life.sbatch unchanged). usage: v1b5_life_set.sbatch SET
set -euo pipefail
SET=$1
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
IN=$R/out/v1c_$SET; OUT=$R/out/v1b5_life_$SET; mkdir -p "$OUT"
[ -f $IN/.done ] || { echo FATAL v1c; exit 1; }
W=$SLURM_TMPDIR/t; mkdir -p "$W"; NCPU=$SLURM_CPUS_PER_TASK
module load seqkit/2.5.1 apptainer/1.3.5
QS=$IN/checkv_quality_summary_reps.tsv
python3 -c "
import sys
h=open('$QS').readline().rstrip('\n').split('\t'); qi=h.index('checkv_quality'); ci=h.index('contig_id')
ids=[l.split('\t')[ci] for l in list(open('$QS'))[1:] if l.rstrip('\n').split('\t')[qi] in ('Complete','High-quality','Medium-quality')]
open('$OUT/mediumplus_ids.txt','w').write(''.join(i+'\n' for i in ids)); print('mediumplus', len(ids))"
seqkit grep -f "$OUT/mediumplus_ids.txt" $IN/harmonised_votu_catalogue.fasta -o "$OUT/mediumplus.fasta"
[ "$(grep -c '>' $OUT/mediumplus.fasta)" -eq "$(wc -l < $OUT/mediumplus_ids.txt)" ] || { echo FATAL subset; exit 1; }
SP=$W/recs; mkdir -p "$SP"; seqkit split -i -O "$SP" "$OUT/mediumplus.fasta" > /dev/null 2>&1
cat > $W/inner.sh <<'INNER'
#!/bin/bash
SP="$1"; RES="$2"
echo "bacphlip_version: $(pip show bacphlip 2>/dev/null | grep -i ^version)"
printf "seq_id\tVirulent\tTemperate\tstatus\n" > "$RES"
for f in "$SP"/*.fa "$SP"/*.fasta; do
  [ -f "$f" ] || continue
  name=$(grep -m1 '^>' "$f" | sed 's/^>//; s/[[:space:]].*//')
  if bacphlip -i "$f" >/dev/null 2>&1 && [ -s "$f.bacphlip" ]; then
    read -r vir tem < <(awk -F'\t' 'NR==2{print $2" "$3}' "$f.bacphlip"); printf "%s\t%s\t%s\tok\n" "$name" "$vir" "$tem" >> "$RES"
  else printf "%s\tNA\tNA\tfailed\n" "$name" >> "$RES"; fi
done
INNER
apptainer exec --bind "$SLURM_TMPDIR,/scratch,/project,/lustre06" $SIF/micromamba_base.sif micromamba run -p $ENVS/bacphlip_env bash $W/inner.sh "$SP" "$OUT/mediumplus_bacphlip.tsv"
echo "bacphlip rows: $(($(wc -l < $OUT/mediumplus_bacphlip.tsv)-1))"
touch "$OUT/.done"; echo DONE_OK
