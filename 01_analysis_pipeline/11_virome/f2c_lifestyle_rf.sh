#!/bin/bash
#SBATCH --job-name=vcemg_f2crf
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/f2c_lifestyle_rf.out
# BACPHLIP virulent/temperate on the RF CheckV>=Medium vOTU subset (comparator for the CEMG lifestyle
# calls). Same per-record wrapper as f2b_lifestyle_mediumplus.sh. RF vOTUs come from the RF virome
# catalogue (read-only); outputs go to lifestyle/.
set -u
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/lifestyle; mkdir -p "$OUT"
SIFFILE=$SIF/micromamba_base.sif
BPENV=$ENVS/bacphlip_env
CAT=$RF_VOTU            # ${WORK_DIR}/rumen_isolates/virome/checkv_votu/votu_catalogue.fasta (15,515)
QS=$RF_VOTU_QS         # .../checkv_quality_summary.tsv
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
module load seqkit/2.5.1 2>/dev/null
ts(){ date "+%Y-%m-%d %H:%M:%S"; }

# 1) RF Medium+ id list + subset fasta
awk -F'\t' 'NR>1 && ($8=="Complete"||$8=="High-quality"||$8=="Medium-quality"){print $1}' "$QS" > "$OUT/rf_mediumplus_ids.txt"
NID=$(wc -l < "$OUT/rf_mediumplus_ids.txt")
echo "[$(ts)] RF CheckV>=Medium vOTUs: $NID"
seqkit grep -f "$OUT/rf_mediumplus_ids.txt" "$CAT" -o "$OUT/rf_mediumplus.fasta" 2>/dev/null
NS=$(grep -c '^>' "$OUT/rf_mediumplus.fasta")
echo "[$(ts)] RF subset fasta seqs: $NS"
[ "$NS" -gt 0 ] || { echo "FATAL empty RF subset"; exit 1; }

# 2) per-record split
SP=$SLURM_TMPDIR/recs; mkdir -p "$SP"
seqkit split -i -O "$SP" "$OUT/rf_mediumplus.fasta" >/dev/null 2>&1
NF=$(ls "$SP"/*.fa "$SP"/*.fasta 2>/dev/null | wc -l)
echo "[$(ts)] RF per-record files: $NF"

# 3) resilient per-record bacphlip inside ONE container session
RES=$OUT/rf_votu_lifestyle_bacphlip.tsv
cat > $SLURM_TMPDIR/run_inner_rf.sh <<'INNER'
#!/bin/bash
SP="$1"; RES="$2"
printf "seq_id\tVirulent\tTemperate\tstatus\n" > "$RES"
ok=0; fail=0
for f in "$SP"/*.fa "$SP"/*.fasta; do
  [ -f "$f" ] || continue
  name=$(grep -m1 '^>' "$f" | sed 's/^>//; s/[[:space:]].*//')
  rm -f "$f.bacphlip"
  if bacphlip -i "$f" >/dev/null 2>&1 && [ -s "$f.bacphlip" ]; then
    read -r vir tem < <(awk -F'\t' 'NR==2{print $2" "$3}' "$f.bacphlip")
    printf "%s\t%s\t%s\tok\n" "$name" "$vir" "$tem" >> "$RES"
    ok=$((ok+1))
  else
    printf "%s\tNA\tNA\tfailed\n" "$name" >> "$RES"
    fail=$((fail+1))
  fi
done
echo "INNER_DONE ok=$ok fail=$fail"
INNER
chmod +x $SLURM_TMPDIR/run_inner_rf.sh
apptainer exec --bind "$SLURM_TMPDIR,/scratch" "$SIFFILE" \
  micromamba run -p "$BPENV" bash $SLURM_TMPDIR/run_inner_rf.sh "$SP" "$RES"
echo "[$(ts)] container rc=$?"

# 4) summary + CEMG comparison
python3 - "$RES" "$OUT/STAGE_F_LIFE_SUMMARY_RF.txt" <<'PY'
import sys
res,summ=sys.argv[1],sys.argv[2]
n=vir=tem=fail=0
with open(res) as fh:
    next(fh)
    for line in fh:
        p=line.rstrip("\n").split("\t")
        if len(p)<4: continue
        if p[3]=="ok":
            try:
                pv=float(p[1]); n+=1
                if pv>=0.5: vir+=1
                else: tem+=1
            except: fail+=1
        else: fail+=1
with open(summ,"w") as s:
    s.write("GAP A — RF virome lifestyle (BACPHLIP) — CheckV>=Medium RF vOTU subset\n")
    s.write(f"RF vOTUs scored: {n}\n")
    s.write(f"  virulent (P>=0.5): {vir} ({100*vir/n if n else 0:.1f}%)\n")
    s.write(f"  temperate: {tem} ({100*tem/n if n else 0:.1f}%)\n")
    s.write(f"  failed/excluded: {fail}\n\n")
    s.write("CEMG comparator (290 CheckV>=Medium vOTUs): virulent 124 (42.8%) / temperate 166 (57.2%)\n")
    s.write("Hypothesis: enrichment cultures skew MORE temperate (prophage induction in growing hosts).\n")
    s.write("CAVEAT: small RF medium+ N (RF 0.44% medium+ vs CEMG 1.14%); BACPHLIP over-calls virulent on\n")
    s.write("fragmented genomes. CRISPR/prophage host-linkage is itself temperate-biased — see overlap check.\n")
print(open(summ).read())
PY
echo "[$(ts)] === GAP A RF lifestyle DONE ==="
touch "$OUT/.rf_lifestyle_done"
