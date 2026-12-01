#!/bin/bash
# =============================================================================
# ann_setup.sh - shared env for the Rumen CEMG functional-annotation run (HPC)
# SOURCE this after 00_setup_paths.sh. Adds annotation paths, container names,
# DB paths, an antiSMASH-safe writable-overlay wrapper, and a genome resolver.
# =============================================================================
_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${_here}/00_setup_paths.sh"

# ---- annotation layout (all durable outputs on /project) --------------------
export ANN="${PROJECT}/results/annotation"
export REPS="${CATALOG}/representatives_final"          # 412 rep MAGs (*.fa)
export MANIFEST="${ANN}/manifest/genome_manifest.tsv"
export MARKERS="${ANN}/markers"
export GTDB_DIR="${CATALOG}/gtdbtk_final"               # populated by GTDB-Tk
export TOOLS="${PROJECT_BASE}/tools"

# ---- containers (.sif basenames fed to app/app_w) ---------------------------
export C_BAKTA="bakta_1.10.4"
export C_ANTISMASH="antismash_8"
export C_GAPSEQ="gapseq_2.1.0"
export C_DRAM="dram_1.5.0"

# ---- databases / patches / METABOLIC ---------------------------------------
export BAKTA_DB="${TOOLS}/databases/bakta/db"
export ANTISMASH_DB="${TOOLS}/databases/antismash"
export GAPSEQ_SEQ="${TOOLS}/databases/gapseq/seq"       # holds Bacteria/ Archaea/
export DRAM_CONFIG="${TOOLS}/databases/dram/mag_annotator_config/CONFIG"
export DRAM_PATCH="${TOOLS}/patches/annotate_bins_dram150_patched.py"
export DRAM_PATCH_TARGET="/usr/local/lib/python3.11/site-packages/mag_annotator/annotate_bins.py"
export METABOLIC_PL="${TOOLS}/envs/METABOLIC/METABOLIC-G.pl"
export METABOLIC_ENV="${TOOLS}/envs/metabolic-4.0"
export MICROMAMBA="${TOOLS}/envs/micromamba"

mkdir -p "${ANN}"/{bakta,antismash,gapseq,dram,metabolic,combined,manifest,logs,markers} 2>/dev/null || true

# ---- antiSMASH-8 needs a writable overlay (writes SVM .pkl classifiers into its
# own image on first run). --writable-tmpfs is RAM-backed with a tiny default
# (~16 MB) and dies with ENOSPC. Use a per-task sized ext3 overlay in $SLURM_TMPDIR
# (node-local, disposable, no concurrent-writer risk). Verified on apptainer 1.4.5.
app_w() {
  local sif="$1"; shift
  local binds="${APPTAINER_BINDS}"
  [[ -n "${SLURM_TMPDIR:-}" ]] && binds="${binds} --bind ${SLURM_TMPDIR}"
  local ov="${SLURM_TMPDIR:-/tmp}/ovl_${sif}_${SLURM_ARRAY_TASK_ID:-x}_$$.img"
  apptainer overlay create --size 4096 "${ov}" >/dev/null 2>&1 || { echo "overlay create failed" >&2; return 1; }
  apptainer exec --overlay "${ov}" ${binds} "${CONTAINERS}/${sif}.sif" ${*}
  local rc=$?
  rm -f "${ov}"
  return ${rc}
}

# ---- deterministic genome resolver for array tasks --------------------------
# Usage: resolve_genome <1-based-index>  -> sets FA (path) and GID (basename)
resolve_genome() {
  local idx="$1"
  mapfile -t _GENOMES < <(ls "${REPS}"/*.fa 2>/dev/null | sort)
  [[ ${#_GENOMES[*]} -eq 412 ]] || echo "WARN: expected 412 reps, found ${#_GENOMES[*]}" >&2
  FA="${_GENOMES[$((idx-1))]}"
  [[ -n "${FA}" && -f "${FA}" ]] || die "no genome at index ${idx}"
  GID="$(basename "${FA}" .fa)"
}

# ---- GTDB domain (Bacteria|Archaea) for a genome id -------------------------
# Reads gtdbtk_final summaries; archaeal iff classification starts d__Archaea.
gtdb_domain() {
  local gid="$1" cls=""
  local bac="${GTDB_DIR}/gtdbtk.bac120.summary.tsv"
  local ar="${GTDB_DIR}/gtdbtk.ar53.summary.tsv"
  if [[ -f "${ar}" ]]  && grep -qP "^${gid}\t" "${ar}";  then echo "Archaea";  return; fi
  if [[ -f "${bac}" ]] && grep -qP "^${gid}\t" "${bac}"; then echo "Bacteria"; return; fi
  echo "Bacteria"   # safe default if unclassified (rumen catalog is bacteria-dominated)
}
