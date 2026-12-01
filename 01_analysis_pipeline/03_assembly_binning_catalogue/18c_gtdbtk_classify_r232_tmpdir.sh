#!/bin/bash
# =============================================================================
# 18c_gtdbtk_classify_r232_tmpdir.sh - Rumen CEMG 2026 (step 5: GTDB-Tk R232)
# -----------------------------------------------------------------------------
# One combined job that EXTRACTS the R232 data pack into node-local $SLURM_TMPDIR
# (its own inode pool, wiped at job end), verifies it, and classifies the 412
# final reps. This is the inode-safe path: the ~240k reference files never touch
# the Lustre /scratch inode quota. Only the small classify output is copied back.
#
# Requires: gtdbtk_2.7.1 container (needs r232; COMPATIBLE_REF_DATA_VERSIONS=['r232'])
#           tarball at ${WORK_DIR}/gtdbtk_r232_db/gtdbtk_r232_data.tar.gz
# Usage:  sbatch --job-name=gtdbtk 18c_gtdbtk_classify_r232_tmpdir.sh
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=248G
#SBATCH --tmp=250G
#SBATCH --time=24:00:00
#SBATCH --output=${PROJECT_DIR}/logs/gtdbtk_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/gtdbtk_%x_%j.err

set -euo pipefail
source "${PROJECT_DIR}/scripts/00_setup_paths.sh"

THREADS="${SLURM_CPUS_PER_TASK:-32}"
C_GTDBTK="gtdbtk_2.7.1"
REPS="${CATALOG}/representatives_final"
OUT="${CATALOG}/gtdbtk_final"
TAR="${WORK_DIR}/gtdbtk_r232_db/gtdbtk_r232_data.tar.gz"
DBDIR="${SLURM_TMPDIR}/gtdb_r232"

# --- persist logs on ANY exit (the real error must survive $SLURM_TMPDIR wipe) ---
LOGSAVE="${PROJECT}/logs/gtdbtk_tmpdir_${SLURM_JOB_ID:-manual}"
cleanup() {
  mkdir -p "${LOGSAVE}"
  for f in "${OUT}/gtdbtk.log" "${OUT}/gtdbtk.warnings.log"; do
    [[ -f "$f" ]] && cp -f "$f" "${LOGSAVE}/"
  done
  return 0
}
trap cleanup EXIT

echo "=== step 5: GTDB-Tk R232 classify_wf (final reps, tmpdir extract) ==="; echo "Started: $(date)"
ensure_apptainer
[[ -d "${REPS}" ]] || die "final reps not found: ${REPS}"
NREP=$(ls "${REPS}"/*.fa 2>/dev/null | wc -l); echo "genomes to classify: ${NREP}"
[[ "${NREP}" -gt 0 ]] || die "no final reps"
[[ -f "${TAR}" ]] || die "r232 tarball not found: ${TAR}"

# --- 1) extract r232 pack into node-local scratch ---
echo "[extract] ${TAR} -> ${DBDIR} : $(date)"
mkdir -p "${DBDIR}"
if command -v pigz >/dev/null 2>&1; then tar -I pigz -xf "${TAR}" -C "${DBDIR}"; else tar xzf "${TAR}" -C "${DBDIR}"; fi
DATAPATH=$(find "${DBDIR}" -maxdepth 2 -type d -name "markers" -exec dirname {} \; 2>/dev/null | head -1)
[[ -z "${DATAPATH}" ]] && DATAPATH=$(find "${DBDIR}" -maxdepth 2 -type d -name "release2*" | head -1)
[[ -n "${DATAPATH}" && -d "${DATAPATH}" ]] || die "r232 data path not resolved under ${DBDIR}"
echo "[extract] GTDBTK_DATA_PATH=${DATAPATH} : $(date)"
[[ -f "${DATAPATH}/skani/database/markers.bin" ]] || die "skani sketch missing after extract: ${DATAPATH}/skani/database/markers.bin"
echo "[extract] skani sketch present: $(ls -la ${DATAPATH}/skani/database/markers.bin | awk '{print $5}') bytes"

export APPTAINERENV_GTDBTK_DATA_PATH="${DATAPATH}"

# --- 2) smoke test: check_install must pass (verifies skani sketch + all DBs) ---
echo "[check_install] $(date)"
app "${C_GTDBTK}" gtdbtk check_install
echo "[check_install] PASSED : $(date)"

# --- 3) full classify_wf on the 412 reps ---
rm -rf "${OUT}"; mkdir -p "${OUT}"
container_preflight "${C_GTDBTK}" "${REPS}" "${DATAPATH}"
echo "[classify] Running classify_wf on ${NREP} reps : $(date)"
# 2.7.1 uses skani (not Mash); no --mash_db. --scratch_dir keeps pplacer on local disk.
app "${C_GTDBTK}" gtdbtk classify_wf \
    --genome_dir "${REPS}" -x fa \
    --out_dir "${OUT}" \
    --cpus "${THREADS}" --pplacer_cpus 1 \
    --scratch_dir "${SLURM_TMPDIR}"

echo ""; echo "=== GTDB-Tk SUMMARY ==="
for s in "${OUT}"/gtdbtk.bac120.summary.tsv "${OUT}"/gtdbtk.ar53.summary.tsv; do
  [[ -f "$s" ]] && echo "$(basename "$s"): $(($(wc -l < "$s")-1)) genomes"
done
echo "Done: $(date)"
echo "$(date +%Y-%m-%d) step5 GTDB-Tk R232 classify_wf (tmpdir extract): ${NREP} final reps -> ${OUT}" >> "${PROJECT}/metadata/run_log.md"
