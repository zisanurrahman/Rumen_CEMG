#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=48
#SBATCH --mem=249G
#SBATCH --time=16:00:00
#SBATCH --job-name=kraken_public
#SBATCH --output=${PROJECT_DIR}/logs/%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/%x_%j.err
# Build the public-only Kraken2 DB (RUG + MGnify + Anderson + Hungate1000; study MAGs and in-house isolate genomes excluded).
# Stages taxids/library/taxonomy via build_public_kraken_stage.py, builds on NVMe, copies finals to /project.
set -uo pipefail
PROJ=${PROJECT_DIR}
STAGE=${WORK_DIR}/kraken_public_stage
FINAL=${DB_DIR}/kraken2_public_rumen
THREADS="${SLURM_CPUS_PER_TASK:-48}"
DB="${SLURM_TMPDIR:-/tmp}/publicdb"
TIMEBIN=time
say(){ echo "[$(date '+%F %T')] $*"; }
die(){ echo "[$(date '+%F %T')] FATAL: $*" >&2; exit 1; }

# 0) stage (idempotent: skip if library already built)
if [[ ! -s "$STAGE/seqid2taxid.map" || ! -s "$STAGE/library/added/public.fna" ]]; then
  say "=== staging public genomes -> taxids/library/taxonomy ==="
  module load scipy-stack/2024a 2>/dev/null || module load python 2>/dev/null || true
  python3 "$PROJ/scripts/build_public_kraken_stage.py" "$STAGE" || die "staging failed"
fi
NLIB=$(grep -c '^>' "$STAGE/library/added/public.fna" 2>/dev/null || echo 0)
say "staged contigs=$NLIB seqid2taxid=$(wc -l < "$STAGE/seqid2taxid.map") custom-taxa=$(($(wc -l < "$STAGE/public_taxid_registry.tsv")-1))"
[[ "$NLIB" -gt 0 ]] || die "empty library"

# 1) kraken2 build on NVMe
module load StdEnv/2020 gcc/9.3.0 kraken2/2.1.1 || die "kraken2 module"
module load bracken/2.9 2>/dev/null || module load bracken 2>/dev/null || say "WARN: bracken module not loaded"
say "kraken2=$(kraken2 --version|head -1)"
mkdir -p "$DB/library/added" "$DB/taxonomy"
say "copying stage -> NVMe $DB ..."
cp -a "$STAGE/library/added/public.fna" "$DB/library/added/" || die "lib copy"
cp -a "$STAGE/taxonomy/nodes.dmp" "$STAGE/taxonomy/names.dmp" "$DB/taxonomy/" || die "tax copy"
cp -a "$STAGE/seqid2taxid.map" "$DB/seqid2taxid.map" || die "map copy"
say "NVMe staged: $(du -sh "$DB"|cut -f1); free: $(df -h "$DB"|tail -1|awk '{print $4}')"

say "=== kraken2-build --build ($THREADS threads) ==="
"${TIMEBIN}" -v kraken2-build --build --db "$DB" --threads "$THREADS" || die "kraken2-build failed"
[[ -s "$DB/hash.k2d" ]] || die "no hash.k2d"
say "build done. hash.k2d=$(du -h "$DB/hash.k2d"|cut -f1)"

# 2) bracken build (read len 150; the reads are 150bp)
if command -v bracken-build >/dev/null 2>&1; then
  say "=== bracken-build (kmer 35, read 150) ==="
  "${TIMEBIN}" -v bracken-build -d "$DB" -t "$THREADS" -k 35 -l 150 >> "$PROJ/logs/kraken_public_bracken.log" 2>&1 || say "WARN bracken-build failed (kraken DB still usable)"
fi

# 3) copy finals to /project
mkdir -p "$FINAL"
for f in hash.k2d opts.k2d taxo.k2d seqid2taxid.map; do cp -f "$DB/$f" "$FINAL/$f" || die "copy $f"; done
cp -f "$DB"/database*mers.kmer_distrib "$FINAL/" 2>/dev/null || true
cp -f "$STAGE/public_taxid_registry.tsv" "$FINAL/" 2>/dev/null || true
say "final DB: $(ls -lh "$FINAL"/*.k2d | awk '{print $9\"=\"$5}' | tr '\n' ' ')"
say "load size: $(du -ch "$FINAL"/hash.k2d "$FINAL"/opts.k2d "$FINAL"/taxo.k2d | tail -1 | cut -f1)"
say "=== kraken2-inspect ==="; kraken2-inspect --db "$FINAL" --skip-counts 2>/dev/null | head -8
cat > "$FINAL/VERSION.txt" <<EOF
PUBLIC-ONLY rumen Kraken2 DB built $(date '+%F %T') with kraken2/2.1.1 (k=35,l=31)
Composition (public catalogues; NO in-house 412/RGI/SGI): RUG 4941 + MGnify 2729 + Anderson 2809 + Hungate 399
Custom taxids 2e9+ attached under NCBI genus/family via GTDB lineage (Bracken-safe rollup). For Fig 4D de-circularized classification.
EOF
say "=== DONE_OK: $FINAL ==="
touch "$FINAL/.done"
