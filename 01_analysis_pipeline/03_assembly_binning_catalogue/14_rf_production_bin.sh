#!/bin/bash
# =============================================================================
# 14_rf_production_bin.sh - Rumen CEMG 2026 (PRODUCTION RF binning, all cows)
# -----------------------------------------------------------------------------
# metaSPAdes assembly + differential-coverage binning.
# Per cow: map ALL 9 RF dehosted samples (C1..C9) to THAT cow's metaSPAdes RF
# assembly -> 9 coverage columns -> MetaBAT2+MaxBin2+CONCOCT -> DAS_Tool.
# No CheckM2 here (done once over all tagged RF bins in step 2).
#
# Output: results/bins/rf_diffcov/<COW>_spades/dastool/das_tool_DASTool_bins/
# (C1 was binned beforehand with the same protocol and layout, so run this as --array=2-9.)
#
# Usage:  sbatch --array=2-9 --job-name=rf_prodbin 14_rf_production_bin.sh
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=${PROJECT_DIR}/logs/prodbin_%x_%A_%a.out
#SBATCH --error=${PROJECT_DIR}/logs/prodbin_%x_%A_%a.err

set -euo pipefail
source "${PROJECT_DIR}/scripts/00_setup_paths.sh"

if   [[ -n "${1:-}" ]];                     then COW="$1"
elif [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]];   then COW="C${SLURM_ARRAY_TASK_ID}"
else die "provide cow as \$1 or submit as array"; fi

THREADS="${SLURM_CPUS_PER_TASK:-32}"
ASSEMBLY="${PROJECT}/results/assemblies/rf_per_cow/${COW}/scaffolds.fasta"
[[ -f "${ASSEMBLY}" ]] || die "metaSPAdes RF assembly not found: ${ASSEMBLY}"
BIN_OUT="${PROJECT}/results/bins/rf_diffcov/${COW}_spades"
METABAT2_SIF="${CONTAINERS}/metabat2_2.17.sif"; MAXBIN2_SIF="${CONTAINERS}/maxbin2_2.2.7.sif"
CONCOCT_SIF="${CONTAINERS}/concoct_1.1.0.sif"; DASTOOL_SIF="${CONTAINERS}/das_tool_1.1.7.sif"

echo "=== PRODUCTION RF binning ${COW} (metaSPAdes + diff-cov) ==="
echo "Started: $(date) | Host: $(hostname) | Assembly: ${ASSEMBLY}"
module load StdEnv/2023 samtools/1.18 minimap2/2.28 apptainer/1.4.5 seqkit/2.5.1 2>/dev/null \
  || module load StdEnv/2023 samtools/1.18 minimap2/2.28 apptainer seqkit/2.5.1
export APPTAINER_BINDPATH="${SLURM_TMPDIR},/project,/scratch"
STAGE="${SLURM_TMPDIR}/prodbin_${COW}"; BAM_DIR="${STAGE}/bam"; mkdir -p "${BAM_DIR}"
cleanup(){ mkdir -p "${BIN_OUT}/logs_partial"; cp -f "${STAGE}"/*.log "${BIN_OUT}/logs_partial/" 2>/dev/null || true; }
trap cleanup EXIT

touch "${STAGE}/.preflight"
for SIF in "${METABAT2_SIF}" "${CONCOCT_SIF}" "${MAXBIN2_SIF}" "${DASTOOL_SIF}"; do
  apptainer exec "${SIF}" ls "${ASSEMBLY}" "${STAGE}/.preflight" >/dev/null 2>&1 || die "PREFLIGHT FAIL: $(basename "${SIF}")"
done

# --- Map ALL 9 RF dehosted samples -> 9 BAMs ---
BAM_LIST=()
for s in C1 C2 C3 C4 C5 C6 C7 C8 C9; do
  R1="${PROJECT}/results/host_removed/${s}/${s}_dehosted_R1.fastq.gz"
  R2="${PROJECT}/results/host_removed/${s}/${s}_dehosted_R2.fastq.gz"
  [[ -f "${R1}" && -f "${R2}" ]] || die "dehosted reads missing for ${s}"
  BAM="${BAM_DIR}/${s}.bam"
  echo "Mapping ${s} -> ${BAM} ($(date +%H:%M:%S))"
  minimap2 -ax sr -t "${THREADS}" "${ASSEMBLY}" "${R1}" "${R2}" | samtools sort --threads 8 -m 4G -T "${STAGE}/sort_${s}" -o "${BAM}"
  samtools index "${BAM}"
  BAM_LIST+=("${BAM}")
done
echo "Mapped ${#BAM_LIST[*]} samples (9 cov cols): $(date)"

DEPTH="${STAGE}/depth.txt"
apptainer exec "${METABAT2_SIF}" jgi_summarize_bam_contig_depths --outputDepth "${DEPTH}" ${BAM_LIST[*]}
ABUND_DIR="${STAGE}/maxbin2_abund"; mkdir -p "${ABUND_DIR}"; ABUND_LIST="${STAGE}/abund_list.txt"; > "${ABUND_LIST}"
for (( i=0; i<${#BAM_LIST[*]}; i++ )); do COL=$(( 4 + i*2 )); awk -v c="${COL}" 'NR>1{print $1"\t"$c}' "${DEPTH}" > "${ABUND_DIR}/s_${i}.txt"; echo "${ABUND_DIR}/s_${i}.txt" >> "${ABUND_LIST}"; done

CONCOCT_DIR="${STAGE}/concoct"; CONCOCT_OUT="${CONCOCT_DIR}/output"; CONCOCT_BINS="${CONCOCT_DIR}/bins"; mkdir -p "${CONCOCT_OUT}" "${CONCOCT_BINS}"
C10K="${CONCOCT_DIR}/c10k.fa"; BED="${CONCOCT_DIR}/c10k.bed"; COV="${CONCOCT_DIR}/cov.tsv"
CASM="${STAGE}/asm_concoct.fa"; seqkit seq -m 1000 "${ASSEMBLY}" -o "${CASM}"
apptainer exec "${CONCOCT_SIF}" cut_up_fasta.py "${CASM}" -c 10000 -o 0 --merge_last -b "${BED}" > "${C10K}"
apptainer exec "${CONCOCT_SIF}" concoct_coverage_table.py "${BED}" ${BAM_LIST[*]} > "${COV}"

METABAT2_DIR="${STAGE}/metabat2"; MAXBIN2_DIR="${STAGE}/maxbin2"; mkdir -p "${METABAT2_DIR}" "${MAXBIN2_DIR}"
apptainer exec "${METABAT2_SIF}" metabat2 -i "${ASSEMBLY}" -a "${DEPTH}" -o "${METABAT2_DIR}/bin" -t 8 --minContig 1500 > "${STAGE}/metabat2.log" 2>&1 &
PID_MB=$!
apptainer exec "${MAXBIN2_SIF}" run_MaxBin.pl -contig "${ASSEMBLY}" -abund_list "${ABUND_LIST}" -out "${MAXBIN2_DIR}/bin" -thread 12 > "${STAGE}/maxbin2.log" 2>&1 &
PID_MX=$!
apptainer exec "${CONCOCT_SIF}" concoct --composition_file "${C10K}" --coverage_file "${COV}" -b "${CONCOCT_OUT}/" --threads 12 > "${STAGE}/concoct.log" 2>&1 &
PID_CC=$!
FAIL=0; wait "${PID_MB}"||FAIL=1; wait "${PID_MX}"||FAIL=1; wait "${PID_CC}"||FAIL=1
if [[ "$FAIL" -ne 0 ]]; then for l in metabat2 maxbin2 concoct; do echo "--- $l ---" >&2; cat "${STAGE}/$l.log" >&2; done; exit 1; fi

apptainer exec "${CONCOCT_SIF}" merge_cutup_clustering.py "${CONCOCT_OUT}/clustering_gt1000.csv" > "${CONCOCT_OUT}/clustering_merged.csv"
apptainer exec "${CONCOCT_SIF}" extract_fasta_bins.py "${ASSEMBLY}" "${CONCOCT_OUT}/clustering_merged.csv" --output_path "${CONCOCT_BINS}"

DASTOOL_DIR="${STAGE}/dastool"; DASTOOL_OUT="${DASTOOL_DIR}/output"; mkdir -p "${DASTOOL_OUT}"
apptainer exec "${DASTOOL_SIF}" Fasta_to_Contig2Bin.sh -i "${METABAT2_DIR}" -e fa    > "${DASTOOL_DIR}/metabat2.tsv"
apptainer exec "${DASTOOL_SIF}" Fasta_to_Contig2Bin.sh -i "${MAXBIN2_DIR}"  -e fasta > "${DASTOOL_DIR}/maxbin2.tsv"
apptainer exec "${DASTOOL_SIF}" Fasta_to_Contig2Bin.sh -i "${CONCOCT_BINS}" -e fa    > "${DASTOOL_DIR}/concoct.tsv"
CKPT="${BIN_OUT}/checkpoint"; mkdir -p "${CKPT}"; cp "${DASTOOL_DIR}"/*.tsv "${CKPT}/" 2>/dev/null || true
apptainer exec "${DASTOOL_SIF}" DAS_Tool -i "${DASTOOL_DIR}/metabat2.tsv,${DASTOOL_DIR}/maxbin2.tsv,${DASTOOL_DIR}/concoct.tsv" \
  -l metabat2,maxbin2,concoct -c "${ASSEMBLY}" -o "${DASTOOL_OUT}/das_tool" --write_bins --threads "${THREADS}" > "${STAGE}/dastool.log" 2>&1 || echo "WARN: DAS_Tool nonzero"

NB=$(ls "${DASTOOL_OUT}/das_tool_DASTool_bins"/*.fa 2>/dev/null | wc -l)
echo "${COW} DAS_Tool consensus bins: ${NB}"
mkdir -p "${BIN_OUT}"; cp "${DEPTH}" "${BIN_OUT}/depth.txt"; cp -r "${DASTOOL_OUT}" "${BIN_OUT}/dastool" 2>/dev/null || true; cp "${STAGE}"/*.log "${BIN_OUT}/" 2>/dev/null || true
echo "Done ${COW}: $(date)"
echo "$(date +%Y-%m-%d) PROD RF bin ${COW}: ${NB} DAS_Tool bins -> ${BIN_OUT}" >> "${PROJECT}/metadata/run_log.md"
