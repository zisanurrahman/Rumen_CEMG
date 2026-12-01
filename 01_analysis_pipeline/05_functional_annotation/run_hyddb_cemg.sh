#!/bin/bash
#SBATCH --job-name=cemg_hyddb
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=0:40:00
#SBATCH --output=${PROJECT_DIR}/logs/hyddb_%j.log
# HydDB/Greening hydrogenase classification for the 412 representative genomes.
set -uo pipefail
PROJ=${PROJECT_DIR}
ANN=$PROJ/results/annotation
BAKTA=$ANN/bakta
OH=$ANN/hydrogenases; mkdir -p "$OH"
HW=${SLURM_TMPDIR:-/tmp}/hyddb; mkdir -p "$HW"
TOOLS=${TOOLS_DIR}/HydDB
export HMM=$TOOLS/hmm_profiles/HydDB_all_MM2022.hmm
export DMND=$TOOLS/hyddb.dmnd
export COMBINE=$PROJ/scripts/hyddb_combine.py
export OH HW BAKTA
ENV=${ENV_DIR}/env_mge
set +u; source "$ENV/bin/activate"; set -u
run_one(){
  GID="$1"
  FAA="$BAKTA/$GID/$GID.faa"; GFF="$BAKTA/$GID/$GID.gff3"
  [[ -s "$FAA" ]] || { echo "MISS $GID"; return; }
  hmmsearch --cpu 2 --domT 15.9 --domtblout "$HW/$GID.domtbl" "$HMM" "$FAA" >/dev/null 2>&1
  diamond blastp -q "$FAA" -d "$DMND" -o "$HW/$GID.dia.tsv" --ultra-sensitive \
      --max-target-seqs 1 --outfmt 6 qseqid sseqid pident evalue bitscore --threads 2 --quiet 2>/dev/null
  python3 "$COMBINE" --domtbl "$HW/$GID.domtbl" --diamond "$HW/$GID.dia.tsv" \
      --gff "$GFF" --gid "$GID" --out "$OH/$GID.hyd.tsv" 2>>"$HW/combine.err"
  echo "OK $GID $(($(wc -l < "$OH/$GID.hyd.tsv")-1))"
}
export -f run_one
ls "$BAKTA" | xargs -P 8 -I{} bash -c 'run_one "$1"' _ {}
echo "DONE hyddb all: $(ls "$OH"/*.hyd.tsv 2>/dev/null | wc -l) tsv"
