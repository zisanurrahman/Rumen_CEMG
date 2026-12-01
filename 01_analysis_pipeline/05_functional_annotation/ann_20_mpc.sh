#!/bin/bash
#SBATCH --job-name=ann_mpc
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --output=${PROJECT_DIR}/results/annotation/logs/mpc_%A_%a.out
#SBATCH --error=${PROJECT_DIR}/results/annotation/logs/mpc_%A_%a.err
# Metabolic pathway completeness: gapseq 2.1.0 (offline -O -D, GTDB domain-routed)
# + DRAM 1.5.0 (patched annotate+distill) + METABOLIC-G 4.0. reps only.
# resilient: each tool is independent (own .done marker, continue on failure) so
# one broken tool never blocks the other two. Inode-safe ($SLURM_TMPDIR; METABOLIC
# writes ~10k files/genome) -> copy only finals to /project.
set -uo pipefail
source "${PROJECT_DIR}/scripts/ann_setup.sh"
ensure_apptainer
resolve_genome "${SLURM_ARRAY_TASK_ID}"
DOM="$(gtdb_domain "${GID}")"
echo "[$(date '+%F %T')] MPC ${GID} domain=${DOM}"
WORK="${SLURM_TMPDIR}/mpc_${GID}"
mkdir -p "${WORK}"/{gapseq,dram,metabolic_in,metabolic_out}
cp "${FA}" "${WORK}/metabolic_in/${GID}.fasta"
OG="${ANN}/gapseq/${GID}"; OD="${ANN}/dram/${GID}"; OM="${ANN}/metabolic/${GID}"

DRAM_CONFIG_TARGET="/usr/local/lib/python3.11/site-packages/mag_annotator/CONFIG"
dram_exec() {
  local binds="${APPTAINER_BINDS} --bind ${SLURM_TMPDIR}"
  apptainer exec ${binds} \
    --bind "${DRAM_PATCH}:${DRAM_PATCH_TARGET}" \
    --bind "${DRAM_CONFIG}:${DRAM_CONFIG_TARGET}" \
    "${CONTAINERS}/${C_DRAM}.sif" ${*}
}

# ---------- gapseq ----------
MG="${MARKERS}/mpc_gapseq.${GID}.done"
if [[ -f "${MG}" ]]; then echo "skip gapseq (done)"; else
  if ( cd "${WORK}/gapseq" && app "${C_GAPSEQ}" gapseq doall -t "${DOM}" -O -D "${GAPSEQ_SEQ}" "${FA}" ); then
    mkdir -p "${OG}"; cp "${WORK}/gapseq/"*.tbl "${WORK}/gapseq/"*.xml "${WORK}/gapseq/"*.RDS "${OG}/" 2>/dev/null
    if ls "${OG}"/*.tbl >/dev/null 2>&1; then touch "${MG}"; echo "OK gapseq ${GID}"; else echo "FAIL gapseq ${GID} (no .tbl)"; fi
  else echo "FAIL gapseq ${GID} (exit $?)"; fi
fi

# ---------- DRAM annotate + distill ----------
MD="${MARKERS}/mpc_dram.${GID}.done"
if [[ -f "${MD}" ]]; then echo "skip dram (done)"; else
  if dram_exec DRAM.py annotate -i "${FA}" -o "${WORK}/dram/annotate" --config_loc "${DRAM_CONFIG}" --threads "${SLURM_CPUS_PER_TASK}" \
       && [[ -s "${WORK}/dram/annotate/annotations.tsv" ]] \
       && dram_exec DRAM.py distill -i "${WORK}/dram/annotate/annotations.tsv" -o "${WORK}/dram/distill" --config_loc "${DRAM_CONFIG}"; then
    mkdir -p "${OD}"
    cp "${WORK}/dram/annotate/annotations.tsv" "${WORK}/dram/annotate/trnas.tsv" "${OD}/" 2>/dev/null
    cp -r "${WORK}/dram/distill/." "${OD}/distill/" 2>/dev/null
    if [[ -s "${OD}/annotations.tsv" ]]; then touch "${MD}"; echo "OK dram ${GID}"; else echo "FAIL dram ${GID} (no annotations)"; fi
  else echo "FAIL dram ${GID} (annotate/distill)"; fi
fi

# ---------- METABOLIC-G ----------
MM="${MARKERS}/mpc_metabolic.${GID}.done"
if [[ -f "${MM}" ]]; then echo "skip metabolic (done)"; else
  # PATH-based activation (env has its own perl + hmmsearch/prodigal); conda/micromamba
  # activate does not work non-interactively for this env.
  if PATH="${METABOLIC_ENV}/bin:${PATH}" "${METABOLIC_ENV}/bin/perl" "${METABOLIC_PL}" \
        -in-gn "${WORK}/metabolic_in" -o "${WORK}/metabolic_out" -t "${SLURM_CPUS_PER_TASK}"; then
    mkdir -p "${OM}"
    cp -r "${WORK}/metabolic_out/KEGG_identifier_result" "${OM}/" 2>/dev/null
    cp "${WORK}/metabolic_out/"*worksheet* "${OM}/" 2>/dev/null
    cp "${WORK}/metabolic_out/METABOLIC_result"* "${OM}/" 2>/dev/null
    touch "${MM}"; echo "OK metabolic ${GID}"
  else echo "FAIL metabolic ${GID} (perl exit $?)"; fi
fi

# ---------- umbrella marker iff all three succeeded ----------
if [[ -f "${MG}" && -f "${MD}" && -f "${MM}" ]]; then
  touch "${MARKERS}/mpc.${GID}.done"; echo "[$(date '+%F %T')] DONE MPC ${GID} (all 3)"
else
  echo "[$(date '+%F %T')] PARTIAL MPC ${GID}: gapseq=$([[ -f ${MG} ]]&&echo y||echo n) dram=$([[ -f ${MD} ]]&&echo y||echo n) metabolic=$([[ -f ${MM} ]]&&echo y||echo n)"
fi
