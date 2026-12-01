#!/bin/bash
#SBATCH --job-name=vcemg_f2life
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=16:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/f2_lifestyle.out
# STAGE F (lifestyle) - BACPHLIP virulent/temperate on the COMBINED catalogue (micromamba bacphlip_env,
# numpy np.float shim baked into env). --multi_fasta in $SLURM_TMPDIR (many per-record temp files).
set -u
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/lifestyle; mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "already done"; exit 0; }
SIFFILE=$SIF/micromamba_base.sif
BPENV=$ENVS/bacphlip_env
VOTU=$WORK/combined/combined_votu_catalogue.fasta
[ -s "$SIFFILE" ] || { echo "FATAL missing $SIFFILE"; exit 1; }
[ -f "$VOTU" ] || { echo "FATAL missing combined catalogue"; exit 1; }
module load apptainer/1.3.5 2>/dev/null || module load apptainer 2>/dev/null
W=$SLURM_TMPDIR/bp; mkdir -p "$W"; cp "$VOTU" "$W/votu.fasta"
echo "bacphlip on $(grep -c '^>' "$W/votu.fasta") seqs"
apptainer exec --bind "$SLURM_TMPDIR,/scratch" "$SIFFILE" \
  micromamba run -p "$BPENV" bacphlip -i "$W/votu.fasta" --multi_fasta > "$OUT/bacphlip.log" 2>&1
RC=$?
echo "bacphlip exit=$RC"
if [ -s "$W/votu.fasta.bacphlip" ]; then
  cp "$W/votu.fasta.bacphlip" "$OUT/votu_lifestyle_bacphlip.tsv"
  python3 - "$OUT/votu_lifestyle_bacphlip.tsv" "$OUT/STAGE_F_LIFE_SUMMARY.txt" << 'PY'
import sys
f,summ=sys.argv[1],sys.argv[2]
n=vir=tem=0
with open(f) as fh:
    h=fh.readline().rstrip("\n").split("\t")
    vi=h.index("Virulent") if "Virulent" in h else 1
    for line in fh:
        p=line.rstrip("\n").split("\t"); n+=1
        try: pv=float(p[vi])
        except: continue
        if pv>=0.5: vir+=1
        else: tem+=1
with open(summ,"w") as s:
    s.write("STAGE F lifestyle (BACPHLIP)\n")
    s.write(f"vOTUs scored: {n}\n")
    s.write(f"virulent (P>=0.5): {vir} ({100*vir/n if n else 0:.1f}%)\n")
    s.write(f"temperate: {tem} ({100*tem/n if n else 0:.1f}%)\n")
    s.write("NOTE: BACPHLIP over-calls virulent on fragmented genomes; trust CheckV>=Medium subset.\n")
print(open(summ).read())
PY
  echo "=== STAGE F LIFE SUMMARY ==="; cat "$OUT/STAGE_F_LIFE_SUMMARY.txt"
  touch "$OUT/.done"
else
  echo "NO bacphlip output (rc=$RC). tail:"; tail -25 "$OUT/bacphlip.log"; exit ${RC:-1}
fi
