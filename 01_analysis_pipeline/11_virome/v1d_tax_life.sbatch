#!/bin/bash
#SBATCH --job-name=v15_v1d_taxlife
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${PROJECT_DIR}/revision_2026-11-18/logs/v1d_taxlife_%j.out
# Harmonised virome, step 3: (a) geNomad annotate on the harmonised reps (= f1_taxonomy.sh recipe);
# (b) BACPHLIP on CheckV >= Medium harmonised reps, per-record wrapper (= f2b_lifestyle_mediumplus.sh recipe).
set -euo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
R=${PROJECT_DIR}/revision_2026-11-18
IN=$R/out/v1c_harmonised; OUT=$R/out/v1d_taxlife; mkdir -p "$OUT"
[ -f $IN/.done ] || { echo FATAL v1c; exit 1; }
W=$SLURM_TMPDIR/t; mkdir -p "$W"; NCPU=$SLURM_CPUS_PER_TASK
module load seqkit/2.5.1 apptainer/1.3.5
( set +u; source $ENVS/env_genomad/bin/activate; set -u
  echo "genomad_version: $(genomad --version 2>&1)"
  genomad annotate --cleanup --threads $NCPU $IN/harmonised_votu_catalogue.fasta "$W/gout" "$GENOMAD_DB" > "$OUT/genomad_annotate.log" 2>&1 )
T=$(find "$W/gout" -name '*_taxonomy.tsv'); [ -n "$T" ] || { echo FATAL no taxonomy; exit 1; }
cp "$T" "$OUT/harmonised_votu_taxonomy.tsv"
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
apptainer exec --bind "$SLURM_TMPDIR,/scratch,/project,/lustre06" $SIF/micromamba_base.sif micromamba run -p $ENVS/bacphlip_env bash $W/inner.sh "$SP" "$OUT/harmonised_mediumplus_bacphlip.tsv"
echo "bacphlip rows: $(($(wc -l < $OUT/harmonised_mediumplus_bacphlip.tsv)-1))"
touch "$OUT/.done"; echo DONE_OK
