#!/bin/bash
#SBATCH --job-name=vcemg_f1tax
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=${WORK_DIR}/virome_cemg/logs/f1_taxonomy.out
# STAGE F (taxonomy) - geNomad annotate on the COMBINED vOTU catalogue -> realm..family + novelty.
set -uo pipefail
source ${WORK_DIR}/virome_cemg/PATHS.env
OUT=$WORK/taxonomy; mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "already done"; exit 0; }
VOTU=$WORK/combined/combined_votu_catalogue.fasta
NCPU=${SLURM_CPUS_PER_TASK:-16}
[ -f "$VOTU" ] || { echo "FATAL missing combined catalogue"; exit 1; }
W=$SLURM_TMPDIR/gtax; mkdir -p "$W"; cp "$VOTU" "$W/votu.fasta"
set +u; source $ENVS/env_genomad/bin/activate; set -u
echo "genomad annotate ($(grep -c '^>' "$W/votu.fasta") seqs)"
genomad annotate --cleanup --threads $NCPU "$W/votu.fasta" "$W/gout" "$GENOMAD_DB" > "$OUT/genomad_annotate.log" 2>&1
find "$W/gout" -name '*_taxonomy.tsv' -exec cp {} "$OUT/combined_votu_taxonomy.tsv" \;
[ -s "$OUT/combined_votu_taxonomy.tsv" ] || { echo "NO taxonomy output"; tail -30 "$OUT/genomad_annotate.log"; exit 1; }
# summary: % classified, Caudoviricetes fraction, % family-resolved
python3 - "$OUT/combined_votu_taxonomy.tsv" "$OUT/STAGE_F_TAX_SUMMARY.txt" << 'PY'
import sys
tax, summ = sys.argv[1], sys.argv[2]
n=0; classified=0; caudo=0; family=0
with open(tax) as fh:
    hdr=fh.readline().rstrip("\n").split("\t")
    li = hdr.index("lineage") if "lineage" in hdr else -1
    for line in fh:
        f=line.rstrip("\n").split("\t"); n+=1
        lin = f[li] if li>=0 and li<len(f) else ""
        ranks=[x for x in lin.split(";") if x and x!="Viruses"]
        if ranks: classified+=1
        if "Caudoviricetes" in lin: caudo+=1
        # family-resolved: lineage depth reaching family (>=6 ranks realm..family) or endswith 'viridae'
        if any(r.endswith("viridae") for r in ranks): family+=1
with open(summ,"w") as s:
    s.write("STAGE F taxonomy (geNomad annotate on combined catalogue)\n")
    s.write(f"vOTUs: {n}\n")
    s.write(f"classified (any rank beyond Viruses): {classified} ({100*classified/n if n else 0:.1f}%)\n")
    s.write(f"Caudoviricetes: {caudo} ({100*caudo/n if n else 0:.1f}%)\n")
    s.write(f"family-resolved (*viridae): {family} ({100*family/n if n else 0:.1f}%)\n")
    s.write(f"family-novel (classified but no family): {classified-family}\n")
print(open(summ).read())
PY
echo "=== STAGE F TAX SUMMARY ==="; cat "$OUT/STAGE_F_TAX_SUMMARY.txt"
touch "$OUT/.done"
