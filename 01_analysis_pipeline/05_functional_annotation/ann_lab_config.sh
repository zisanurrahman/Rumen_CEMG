#!/bin/bash
# ann_lab_config.sh - lab-server config for Rumen CEMG functional annotation.
# Lab tools + DBs are staged here; Bakta proteins + antiSMASH GBKs are pulled
# from HPC.
export LABROOT="${ANNOT_DIR}"
export INPUTS="${LABROOT}/inputs"
export RES="${LABROOT}/results"
export MARKERS="${LABROOT}/markers"
export LOGDIR="${LABROOT}/logs"
export CONDA_BASE="${CONDA_BASE}"

# ---- databases ----
export DBCAN_DB="${DB_DIR}/dbcan"
export AMRFINDER_DB="${DB_DIR}/amrfinder"
export VFDB_DMND="${DB_DIR}/vfdb/vfdb_diamond.dmnd"
export PFAM_HMM="${DB_DIR}/antismash/pfam/35.0/Pfam-A.hmm"

# ---- HPC source (pull) ----
export HPC="${HPC_LOGIN}"
export NPROJ="${PROJECT_DIR}"
export HPC_ANN="${NPROJ}/results/annotation"
export HPC_REPS="${NPROJ}/results/catalog/representatives_final"

# ---- concurrency / thresholds ----
export THREADS_PER=8          # threads per tool invocation
export PARALLEL=6             # genomes concurrently (6*8=48 of 72 cores; leaves headroom on the shared lab)
export RGI_COV=90 RGI_ID=90
export VFDB_ID=80 VFDB_COV=80
export MACREL_PROB=0.5

act() { source "${CONDA_BASE}/etc/profile.d/conda.sh"; conda activate "$1"; }
mkdir -p "${RES}"/{dbcan,gutsmash,macrel,rgi,amrfinder,vfdb,bigscape,combined} \
         "${MARKERS}" "${LOGDIR}" "${INPUTS}"/{reps,bakta_faa,antismash_gbk} 2>/dev/null || true
