#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=48
#SBATCH --mem=249G
#SBATCH --time=12:00:00
#SBATCH --job-name=kraken_build
#SBATCH --output=${PROJECT_DIR}/logs/%x_%j.out
# ============================================================
# 11_kraken_build_hpc.sh - build the custom Kraken2 DB on HPC.
# Inputs staged at $STAGE (library/ + taxonomy/{nodes,names}.dmp + seqid2taxid.map).
# Reusing seqid2taxid.map => kraken2-build skips lookup_accession_numbers (no accession2taxid needed).
# Works on NVMe $SLURM_TMPDIR; copies only final DB files to persistent /project.
# ============================================================
set -uo pipefail
PROJ=${PROJECT_DIR}
STAGE=${WORK_DIR}/kraken_build_stage
FINAL=${DB_DIR}/kraken2_custom
THREADS="${SLURM_CPUS_PER_TASK:-48}"
TIMEBIN=time
DB="${SLURM_TMPDIR:-/tmp}/customdb"
LOG="${PROJ}/logs/kraken_build_hpc_${SLURM_JOB_ID:-x}.log"
say(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
die(){ echo "[$(date '+%F %T')] FATAL: $*" | tee -a "$LOG" >&2; exit 1; }

module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1 || die "kraken2 module load failed"
command -v kraken2-build >/dev/null || die "kraken2-build not on PATH"
say "=== HPC Kraken2 build START (threads=$THREADS) kraken2=$(kraken2 --version|head -1)"

# preflight
[[ -d "$STAGE/library" ]] || die "no staged library at $STAGE"
[[ -s "$STAGE/seqid2taxid.map" ]] || die "no seqid2taxid.map (needed to skip lookup)"
[[ -s "$STAGE/taxonomy/nodes.dmp" && -s "$STAGE/taxonomy/names.dmp" ]] || die "no taxonomy dmp"
NLIB=$(find "$STAGE/library/added" -name '*.fna' 2>/dev/null | wc -l)
say "staged: library added=$NLIB, seqid2taxid=$(wc -l < "$STAGE/seqid2taxid.map") lines"

# stage onto NVMe
say "copying stage -> $DB (NVMe) ..."
mkdir -p "$DB"
cp -a "$STAGE/library" "$DB/library" || die "library copy failed"
mkdir -p "$DB/taxonomy"
cp -a "$STAGE/taxonomy/nodes.dmp" "$STAGE/taxonomy/names.dmp" "$DB/taxonomy/" || die "taxonomy copy failed"
cp -a "$STAGE/seqid2taxid.map" "$DB/seqid2taxid.map" || die "seqid2taxid copy failed"
say "NVMe staged: $(du -sh "$DB"|cut -f1); free: $(df -h "$DB"|tail -1|awk '{print $4}')"

# build (seqid2taxid.map present -> skips lookup; runs estimate_capacity + build_db)
say "kraken2-build --build (dedicated $THREADS cores) ..."
set +e
"${TIMEBIN}" -v kraken2-build --build --db "$DB" --threads "$THREADS" >> "$LOG" 2>&1
rc=$?
set -e
[[ $rc -eq 0 ]] || die "kraken2-build failed (exit $rc)"
[[ -s "$DB/hash.k2d" ]] || die "no hash.k2d produced"
say "build done. hash.k2d=$(du -h "$DB/hash.k2d"|cut -f1)"

# copy only final runtime files to persistent /project (NOT library/ intermediates)
mkdir -p "$FINAL"
for f in hash.k2d opts.k2d taxo.k2d seqid2taxid.map; do
  cp -f "$DB/$f" "$FINAL/$f" || die "copy $f to /project failed"
done
[[ -s "$DB/ktaxonomy.tsv" ]] && cp -f "$DB/ktaxonomy.tsv" "$FINAL/" 2>/dev/null || true
say "final DB files in $FINAL:"; ls -lh "$FINAL"/*.k2d | tee -a "$LOG"
say "load size: $(du -ch "$FINAL"/hash.k2d "$FINAL"/opts.k2d "$FINAL"/taxo.k2d | tail -1 | cut -f1)"

# verify
say "kraken2-inspect (verify) ..."
kraken2-inspect --db "$FINAL" --skip-counts 2>>"$LOG" | head -12 | tee -a "$LOG"

# manifest
cat > "$FINAL/VERSION_anderson.txt" <<EOF
Custom Kraken2 DB rebuilt on HPC $(date '+%F %T') with kraken2/2.1.1
Composition: 3860 custom genomes = RGI 1098 + Hungate 395 + SGI 301 + Anderson 2066 (dRep reps, MQ+) + standard library
Built from lab seqid2taxid.map (lookup skipped). Source: LAB_SERVER:${WORK_DIR}/kraken2_db/custom
EOF
say "=== DONE_OK: $FINAL ==="
