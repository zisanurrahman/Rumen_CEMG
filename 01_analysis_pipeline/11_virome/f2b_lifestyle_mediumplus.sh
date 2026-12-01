#!/bin/bash
#SBATCH --job-name=vcemg_f2blife
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/f2b_lifestyle_mediumplus.out
# STAGE F (lifestyle, robust rerun) - BACPHLIP virulent/temperate on the CheckV>=Medium CEMG vOTU subset.
# BACPHLIP calls hmmsearch per six-frame record and, in --multi_fasta mode, aborts the whole batch on the
# first non-zero exit (fragmented contigs). So: (a) restrict to CheckV>=Medium vOTUs, and (b) run per
# record in single-fasta mode inside ONE container session, tolerating individual failures.
set -u
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/lifestyle; mkdir -p "$OUT"
SIFFILE=$SIF/micromamba_base.sif
BPENV=$ENVS/bacphlip_env
CAT=$WORK/checkv_votu/cemg_votu_catalogue.fasta          # CEMG vOTU reps (has all 25,530)
QS=$WORK/checkv_votu/checkv_quality_summary_reps.tsv
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
module load seqkit/2.5.1 2>/dev/null
ts(){ date "+%Y-%m-%d %H:%M:%S"; }

# 1) Medium+ id list + subset fasta
awk -F'\t' 'NR>1 && ($8=="Complete"||$8=="High-quality"||$8=="Medium-quality"){print $1}' "$QS" > "$OUT/mediumplus_ids.txt"
NID=$(wc -l < "$OUT/mediumplus_ids.txt")
echo "[$(ts)] CheckV>=Medium CEMG vOTUs: $NID"
seqkit grep -f "$OUT/mediumplus_ids.txt" "$CAT" -o "$OUT/mediumplus.fasta" 2>/dev/null
NS=$(grep -c '^>' "$OUT/mediumplus.fasta")
echo "[$(ts)] subset fasta seqs: $NS"
[ "$NS" -gt 0 ] || { echo "FATAL empty subset"; exit 1; }

# 2) per-record split (one file per sequence ID)
SP=$SLURM_TMPDIR/recs; mkdir -p "$SP"
seqkit split -i -O "$SP" "$OUT/mediumplus.fasta" >/dev/null 2>&1
NF=$(ls "$SP"/*.fa "$SP"/*.fasta 2>/dev/null | wc -l)
echo "[$(ts)] per-record files: $NF"

# 3) resilient per-record bacphlip inside ONE container session
RES=$OUT/votu_lifestyle_bacphlip.tsv
cat > $SLURM_TMPDIR/run_inner.sh <<'INNER'
#!/bin/bash
SP="$1"; RES="$2"
printf "seq_id\tVirulent\tTemperate\tstatus\n" > "$RES"
ok=0; fail=0
for f in "$SP"/*.fa "$SP"/*.fasta; do
  [ -f "$f" ] || continue
  name=$(grep -m1 '^>' "$f" | sed 's/^>//; s/[[:space:]].*//')
  rm -f "$f.bacphlip"
  if bacphlip -i "$f" >/dev/null 2>&1 && [ -s "$f.bacphlip" ]; then
    # single-fasta output: header row then one data row (index<TAB>Virulent<TAB>Temperate)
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
chmod +x $SLURM_TMPDIR/run_inner.sh

apptainer exec --bind "$SLURM_TMPDIR,/scratch" "$SIFFILE" \
  micromamba run -p "$BPENV" bash $SLURM_TMPDIR/run_inner.sh "$SP" "$RES"
RC=$?
echo "[$(ts)] container rc=$RC"

# 4) summary
python3 - "$RES" "$OUT/STAGE_F_LIFE_SUMMARY.txt" <<'PY'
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
    s.write("STAGE F lifestyle (BACPHLIP) — CheckV>=Medium CEMG vOTU subset\n")
    s.write(f"vOTUs scored: {n}\n")
    s.write(f"virulent (P>=0.5): {vir} ({100*vir/n if n else 0:.1f}%)\n")
    s.write(f"temperate: {tem} ({100*tem/n if n else 0:.1f}%)\n")
    s.write(f"records that failed BACPHLIP (excluded): {fail}\n")
    s.write("SCOPE: restricted to CheckV>=Medium because BACPHLIP over-calls virulent on and/or\n")
    s.write("crashes on fragmented genomes; this is the trustworthy lifestyle subset.\n")
print(open(summ).read())
PY
echo "[$(ts)] === STAGE F LIFE (Medium+) DONE ==="
touch "$OUT/.done_mediumplus"
