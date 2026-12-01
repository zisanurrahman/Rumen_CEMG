#!/bin/bash
# =============================================================================
# 00_setup_paths.sh - shared environment for the CEMG assembly and binning scripts (HPC)
# -----------------------------------------------------------------------------
# SOURCE this file:   source "$(dirname "$0")/00_setup_paths.sh"
# Do not execute directly; it only exports variables/functions.
#
# Container patterns:
#   - app() binds /etc/pki /etc/ssl ${WORK_DIR} ${BASE_DIR} AND
#     $SLURM_TMPDIR when set (apptainer does not auto-bind /scratch /project /localscratch).
#   - container_preflight() fails in seconds if a container cannot see its inputs.
# =============================================================================

# ---- Account / scheduler -----------------------------------------------------
export ACCOUNT="YOUR_ACCOUNT"

# ---- Top-level locations -----------------------------------------------------
export PROJECT_BASE="${BASE_DIR}"
export PROJECT="${PROJECT_BASE}/rumen_metagenome_2026"
export SCRATCH_BASE="${WORK_DIR}"
export CONTAINERS="${PROJECT_BASE}/tools/containers"
export CHECKM2_DB="${PROJECT_BASE}/tools/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd"

# ---- Results layout ----------------------------------------------------------
export ASM_DIR="${PROJECT}/results/assemblies/cemg_per_cow"     # <COW>/scaffolds.fasta
export BINS_DIR="${PROJECT}/results/bins/cemg_per_cow"          # <COW>/.../das_tool_DASTool_bins
export CATALOG="${PROJECT}/results/catalog"                     # MAG-catalog build outputs (this pipeline)
export LOG_DIR="${PROJECT}/logs"
export METADATA="${PROJECT}/metadata"

# ---- Cows --------------------------------------------------------------------
export COWS="C1 C2 C3 C4 C5 C6 C7 C8 C9"

# ---- Containers (.sif basenames, fed to the `app` wrapper) --------------------
export C_METABAT2="metabat2_2.17"
export C_MAXBIN2="maxbin2_2.2.7"
export C_CONCOCT="concoct_1.1.0"
export C_DASTOOL="das_tool_1.1.7"
export C_CHECKM2="checkm2_1.0.2"
export C_DREP="drep_3.5.0"

# =============================================================================
# Per-cow DAS_Tool path resolvers.
# C5 was finished in a manual Phase-2 run  -> bins at <COW>/das_tool_DASTool_bins
# C1-C4,C6-C9 came from the binning array  -> bins at <COW>/dastool/das_tool_DASTool_bins
# =============================================================================
cemg_dastool_bins_dir() {       # -> dir containing the *.fa consensus bins
  local cow="$1"
  if [[ "$cow" == "C5" ]]; then echo "${BINS_DIR}/${cow}/das_tool_DASTool_bins"
  else                          echo "${BINS_DIR}/${cow}/dastool/das_tool_DASTool_bins"; fi
}
cemg_dastool_prefix() {         # -> path prefix; append _contig2bin.tsv / _summary.tsv
  local cow="$1"
  if [[ "$cow" == "C5" ]]; then echo "${BINS_DIR}/${cow}/das_tool_DASTool"
  else                          echo "${BINS_DIR}/${cow}/dastool/das_tool_DASTool"; fi
}

# =============================================================================
# Apptainer wrapper. Usage: app <basename> <cmd> [args...]
#   Binds the Alliance filesystems apptainer does not auto-bind, plus
#   $SLURM_TMPDIR (/localscratch) when running under SLURM.
# =============================================================================
export APPTAINER_VERSION="apptainer/1.4.5"
export APPTAINER_BINDS="--bind /etc/pki --bind /etc/ssl --bind ${WORK_DIR} --bind ${BASE_DIR}"

ensure_apptainer() {
  module load "${APPTAINER_VERSION}" 2>/dev/null || module load apptainer 2>/dev/null || {
    echo "ERROR: could not load apptainer module" >&2; return 1; }
}

app() {
  local binds="${APPTAINER_BINDS}"
  [[ -n "${SLURM_TMPDIR:-}" ]] && binds="${binds} --bind ${SLURM_TMPDIR}"
  local _SIF_NAME="$1"; shift; apptainer exec ${binds} "${CONTAINERS}/${_SIF_NAME}.sif" ${*}
}

# =============================================================================
# Module loaders for host-side (non-container) tools.
# =============================================================================
load_host_tools() {
  module load StdEnv/2023  2>/dev/null || die "module StdEnv/2023 unavailable"
  module load seqkit/2.5.1 2>/dev/null || die "module seqkit/2.5.1 unavailable"
}

# =============================================================================
# Small helpers
# =============================================================================
log_line()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die()       { echo "ERROR: $*" >&2; exit 1; }
done_step() { echo "STEP COMPLETE: $*"; }
ensure_dir(){ mkdir -p "$1"; }

# container_preflight <sif_basename> <path...>
#   Verify the container can see every listed path before the heavy phase.
container_preflight() {
  local _sif="$1"; shift
  echo "[preflight] ${_sif}: verifying paths visible inside container..."
  app "${_sif}" ls ${*} >/dev/null 2>&1 \
    || die "PREFLIGHT FAIL: ${_sif} cannot see: $* — check binds (APPTAINER_BINDS=${APPTAINER_BINDS} + \$SLURM_TMPDIR)"
  echo "[preflight] ${_sif}: OK"
}

mkdir -p "${LOG_DIR}" 2>/dev/null || true
