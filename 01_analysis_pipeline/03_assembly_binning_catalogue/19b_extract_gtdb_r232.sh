#!/bin/bash
# 19b_extract_gtdb_r232.sh - extract the GTDB-Tk R232 data package to /scratch.
# GTDB-Tk 2.7.1 requires R232 (COMPATIBLE_REF_DATA_VERSIONS=['r232']), which ships the skani sketch.
# The extract is ~240k files, so it goes to /scratch. Sets GTDBTK_DATA_PATH for the classify step.
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=6:00:00
#SBATCH --output=${PROJECT_DIR}/logs/gtdb_extract_r232_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/gtdb_extract_r232_%j.err
set -euo pipefail
DEST=${WORK_DIR}/gtdbtk_r232_db
TAR="${DEST}/gtdbtk_r232_data.tar.gz"
[[ -f "${TAR}" ]] || { echo "tarball not found: ${TAR}" >&2; exit 1; }
mkdir -p "${DEST}"
echo "Extracting ${TAR} -> ${DEST} : $(date)"
# pigz speeds the I/O overlap if present; fall back to gzip.
if command -v pigz >/dev/null 2>&1; then
  tar -I pigz -xf "${TAR}" -C "${DEST}"
else
  tar xzf "${TAR}" -C "${DEST}"
fi
echo "Extracted. Top level:"; ls "${DEST}"
# Resolve the data dir = the one containing markers/ + pplacer/ (robust to the
# exact release dir name). Prefer a release2* dir; else the DEST itself.
DATAPATH=$(find "${DEST}" -maxdepth 2 -type d -name "markers" -exec dirname {} \; 2>/dev/null | head -1)
[[ -z "${DATAPATH}" ]] && DATAPATH=$(find "${DEST}" -maxdepth 2 -type d -name "release2*" | head -1)
[[ -z "${DATAPATH}" ]] && DATAPATH="${DEST}"
echo "${DATAPATH}" > "${DEST}/GTDBTK_DATA_PATH.txt"
echo "GTDBTK_DATA_PATH = ${DATAPATH}"
echo "Sanity — expect markers/ pplacer/ skani/ msa/ radii/ metadata/:"
ls "${DATAPATH}"
echo "skani sketch present?"; ls -la "${DATAPATH}/skani/database/markers.bin" 2>&1 || echo "  MISSING markers.bin"
echo "Done: $(date)"
