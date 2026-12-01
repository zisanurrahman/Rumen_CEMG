#!/bin/bash
# ann_lab_call.sh <GID> - run the six lab callers on one genome.
# Each tool has its own .done marker -> partial reruns skip finished tools.
# not set -e: tools run independently; a failure in one must not skip the rest.
set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/ann_lab_config.sh"
GID="${1:?usage: ann_lab_call.sh <GID>}"
FA="${INPUTS}/reps/${GID}.fa"
FAA="${INPUTS}/bakta_faa/${GID}.faa"
LOG="${LOGDIR}/${GID}.call.log"
exec >>"${LOG}" 2>&1
echo "[$(date '+%F %T')] ==== ${GID} ===="
[[ -s "${FA}"  ]] || { echo "MISSING genome ${FA}";   exit 3; }
[[ -s "${FAA}" ]] || { echo "MISSING proteins ${FAA}"; exit 3; }

ok() { echo "[$(date '+%F %T')] OK   $1 ${GID}"; }
bad(){ echo "[$(date '+%F %T')] FAIL $1 ${GID}"; }

# ---------- 1) dbCAN3 (CAZymes; nucleotide, meta mode) ----------
MK="${MARKERS}/dbcan.${GID}.done"
if [[ ! -f "${MK}" ]]; then
  act env_cazyme
  rm -rf "${RES}/dbcan/${GID}"; mkdir -p "${RES}/dbcan/${GID}"
  if run_dbcan CAZyme_annotation --input_raw_data "${FA}" --mode meta \
        --output_dir "${RES}/dbcan/${GID}" --db_dir "${DBCAN_DB}" --threads "${THREADS_PER}" \
        && [[ -s "${RES}/dbcan/${GID}/overview.tsv" ]]; then
    # ≥2-tools-agree CAZyme IDs (config DBCAN_MIN_TOOLS=2), computed post-hoc
    awk -F'\t' 'NR>1{a=($2!="N"&&$2!="-");b=($3!="N"&&$3!="-");c=($4!="N"&&$4!="-");
                if(a+b+c>=2) print $1}' "${RES}/dbcan/${GID}/overview.tsv" \
        > "${RES}/dbcan/${GID}/${GID}_cazyme_ids.txt" 2>/dev/null || true
    touch "${MK}"; ok dbcan; else bad dbcan; fi
  conda deactivate
fi

# gutSMASH runs LAST (moved below) so its slowness (antiSMASH-based, HMM-heavy,
# contends with other lab jobs) never blocks the fast/important callers.

# ---------- 2) macrel 1.6.0 (AMPs; prob>=0.5, macrel only) ----------
MK="${MARKERS}/macrel.${GID}.done"
if [[ ! -f "${MK}" ]]; then
  act env_amp
  rm -rf "${RES}/macrel/${GID}"; mkdir -p "${RES}/macrel/${GID}"
  if macrel contigs --fasta "${FA}" --output "${RES}/macrel/${GID}" --tag "${GID}" \
        --threads "${THREADS_PER}" --force; then
    pred="${RES}/macrel/${GID}/${GID}.prediction.gz"
    [[ -f "${pred}" ]] && zcat "${pred}" | awk -F'\t' -v p="${MACREL_PROB}" 'NR<=1 || $3>=p' \
        > "${RES}/macrel/${GID}/${GID}_filtered.tsv" 2>/dev/null || true
    touch "${MK}"; ok macrel; else bad macrel; fi
  conda deactivate
fi

# ---------- 4/5/6) RGI + AMRFinderPlus + VFDB (proteins) ----------
MK="${MARKERS}/rgi.${GID}.done"
if [[ ! -f "${MK}" ]]; then
  act env_amr
  mkdir -p "${RES}/rgi/${GID}"
  if rgi main --input_sequence "${FAA}" --output_file "${RES}/rgi/${GID}/${GID}_rgi" \
        --input_type protein --local --clean --num_threads "${THREADS_PER}" \
        && [[ -s "${RES}/rgi/${GID}/${GID}_rgi.txt" ]]; then
    awk -F'\t' -v cov="${RGI_COV}" -v id="${RGI_ID}" \
        'NR==1 || ($17>=cov && $10>=id && ($6=="Strict" || $6=="Perfect"))' \
        "${RES}/rgi/${GID}/${GID}_rgi.txt" > "${RES}/rgi/${GID}/${GID}_rgi_filtered.tsv"
    touch "${MK}"; ok rgi; else bad rgi; fi
  conda deactivate
fi

MK="${MARKERS}/amrfinder.${GID}.done"
if [[ ! -f "${MK}" ]]; then
  act env_amr
  mkdir -p "${RES}/amrfinder"
  if amrfinder --protein "${FAA}" -d "${AMRFINDER_DB}" \
        --output "${RES}/amrfinder/${GID}_amrfinder.tsv" --threads "${THREADS_PER}" --plus; then
    touch "${MK}"; ok amrfinder; else bad amrfinder; fi
  conda deactivate
fi

MK="${MARKERS}/vfdb.${GID}.done"
if [[ ! -f "${MK}" ]]; then
  act env_amr
  mkdir -p "${RES}/vfdb"
  if diamond blastp --query "${FAA}" --db "${VFDB_DMND}" \
        --out "${RES}/vfdb/${GID}_vfdb.tsv" \
        --outfmt 6 qseqid sseqid pident length qcovhsp evalue bitscore stitle \
        --threads "${THREADS_PER}" --id "${VFDB_ID}" --query-cover "${VFDB_COV}" \
        --max-target-seqs 1 --evalue 1e-5; then
    touch "${MK}"; ok vfdb; else bad vfdb; fi
  conda deactivate
fi

# ---------- 6) gutSMASH 2.0.1 LAST (MGCs; gut-curated -> caveat; 1h timeout) ----------
MK="${MARKERS}/gutsmash.${GID}.done"
if [[ ! -f "${MK}" ]]; then
  act env_gutsmash
  rm -rf "${RES}/gutsmash/${GID}"; mkdir -p "${RES}/gutsmash/${GID}"
  if timeout 3600 gutsmash "${FA}" --output-dir "${RES}/gutsmash/${GID}" \
        --cpus "${THREADS_PER}" --genefinding-tool prodigal; then
    n=$(find "${RES}/gutsmash/${GID}" -name '*.region*.gbk' | wc -l)
    echo "gutsmash regions=${n}"; touch "${MK}"; ok gutsmash
  else echo "[$(date '+%F %T')] FAIL/timeout gutsmash ${GID}"; fi
  conda deactivate
fi

# per-genome umbrella marker iff all six succeeded
c=0; for t in dbcan gutsmash macrel rgi amrfinder vfdb; do [[ -f "${MARKERS}/${t}.${GID}.done" ]] && c=$((c+1)); done
if [[ ${c} -eq 6 ]]; then touch "${MARKERS}/genome.${GID}.done"; echo "[$(date '+%F %T')] ALL 6 OK ${GID}"; fi
echo "[$(date '+%F %T')] ${GID} tools_done=${c}/6"
