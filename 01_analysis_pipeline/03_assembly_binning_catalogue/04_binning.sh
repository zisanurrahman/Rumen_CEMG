#!/bin/bash
#
# 04_binning.sh - Read-back mapping -> depth -> three-binner ensemble -> DAS_Tool
#
# Usage:
#   sbatch --job-name=bin_C1_CEMG scripts/04_binning.sh C1 CEMG
#   sbatch --job-name=bin_C1_RF   scripts/04_binning.sh C1 RF
#   bash   scripts/04_binning.sh C1 RF --dry-run
#
# CEMG: each plate mapped independently (preserves differential coverage signal).
# RF:   single sample - maps dehosted reads.
#
# BAMs are written to SLURM_TMPDIR (local NVMe, auto-cleaned at job end).
# depth.txt, per-binner bin FASTAs, and DAS_Tool output are copied to /project.
# BAMs are intentionally not copied: depth.txt captures all coverage information
# needed by downstream tools (CheckM2, GTDB-Tk, dRep).
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=${PROJECT_DIR}/logs/binning_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/binning_%x_%j.err

set -euo pipefail

# --- Trap: always copy logs from SLURM_TMPDIR to /project on exit ---
# Ensures dastool.log and binner logs survive even if the job fails before the
# final copy block (SLURM_TMPDIR is auto-cleaned when the job ends).
cleanup() {
    local _ec=$?
    if [[ -n "${STAGE:-}" && -n "${BIN_OUT:-}" ]]; then
        mkdir -p "${BIN_OUT}"
        for _log in metabat2.log maxbin2.log concoct.log dastool.log; do
            [[ -f "${STAGE}/${_log}" ]] && cp "${STAGE}/${_log}" "${BIN_OUT}/${_log}" 2>/dev/null || true
        done
        echo "Trap cleanup: logs saved to ${BIN_OUT}" >&2
    fi
    exit "${_ec}"
}
trap cleanup EXIT

PROJECT=${PROJECT_DIR}
READS_DIR=${READS_DIR}
CONTAINERS=${CONTAINER_DIR}

# --- Argument parsing ---
DRY_RUN=0

# Array mode: sbatch --array=1-4,6-9 04_binning.sh CEMG
# Manual mode: sbatch 04_binning.sh C1 CEMG [--dry-run]
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" && $# -eq 1 ]]; then
    COW="C${SLURM_ARRAY_TASK_ID}"
    TYPE="$1"
elif [[ $# -ge 2 ]]; then
    COW="$1"
    TYPE="$2"
    [[ "${3:-}" == "--dry-run" ]] && DRY_RUN=1
else
    echo "Usage: $0 <COW> <CEMG|RF> [--dry-run]" >&2
    echo "       $0 <CEMG|RF>  (array mode: SLURM_ARRAY_TASK_ID maps to cow number)" >&2
    exit 1
fi

case "${TYPE}" in
    CEMG|RF) ;;
    *) echo "ERROR: TYPE must be CEMG or RF, got '${TYPE}'" >&2; exit 1 ;;
esac

case "${COW}" in
    C[1-9]) ;;
    *) echo "ERROR: COW must be C1–C9, got '${COW}'" >&2; exit 1 ;;
esac

echo "=== Binning: ${COW} ${TYPE} ==="
echo "Started : $(date)"
echo "Host    : $(hostname)"

# --- Resolve paths ---
case "${TYPE}" in
    CEMG) ASSEMBLY="${PROJECT}/results/assemblies/cemg_per_cow/${COW}/scaffolds.fasta" ;;
    RF)   ASSEMBLY="${PROJECT}/results/assemblies/rf_per_cow/${COW}/scaffolds.fasta" ;;
esac

# ${TYPE,,} = bash 4+ lowercase; produces cemg or rf
BIN_OUT="${PROJECT}/results/bins/${TYPE,,}_per_cow/${COW}"

echo "Assembly: ${ASSEMBLY}"
echo "Output  : ${BIN_OUT}"

METABAT2_SIF="${CONTAINERS}/metabat2_2.17.sif"
MAXBIN2_SIF="${CONTAINERS}/maxbin2_2.2.7.sif"
CONCOCT_SIF="${CONTAINERS}/concoct_1.1.0.sif"
DASTOOL_SIF="${CONTAINERS}/das_tool_1.1.7.sif"

# --- Dry-run: enumerate inputs and exit without running ---
if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "=== DRY-RUN MODE: no data written ==="
    [[ -f "${ASSEMBLY}" ]] \
        && echo "Assembly : found ($(du -sh "${ASSEMBLY}" | cut -f1))" \
        || echo "Assembly : NOT YET PRESENT — ${ASSEMBLY}"

    if [[ "${TYPE}" == "RF" ]]; then
        R1="${PROJECT}/results/host_removed/${COW}/${COW}_dehosted_R1.fastq.gz"
        R2="${PROJECT}/results/host_removed/${COW}/${COW}_dehosted_R2.fastq.gz"
        [[ -f "${R1}" ]] \
            && echo "RF R1    : found ($(du -sh "${R1}" | cut -f1))" \
            || echo "RF R1    : MISSING — ${R1}"
        [[ -f "${R2}" ]] \
            && echo "RF R2    : found ($(du -sh "${R2}" | cut -f1))" \
            || echo "RF R2    : MISSING — ${R2}"
    else
        echo "CEMG plates:"
        COUNT=0
        for R1 in "${READS_DIR}/${COW}_"*"_QC_trimmed_R1.fastq.gz"; do
            [[ -e "$R1" ]] || break
            base=$(basename "${R1}" _QC_trimmed_R1.fastq.gz)
            [[ "${base}" == "C5_FAA" ]] && { echo "  EXCLUDED : ${base}"; continue; }
            echo "  ${base}"
            COUNT=$((COUNT + 1))
        done
        echo "  Total plates to map: ${COUNT}"
    fi

    for SIF in "${METABAT2_SIF}" "${MAXBIN2_SIF}" "${CONCOCT_SIF}" "${DASTOOL_SIF}"; do
        [[ -f "${SIF}" ]] \
            && echo "Container: $(basename "${SIF}") ✓" \
            || echo "Container: $(basename "${SIF}") MISSING"
    done
    echo "=== DRY-RUN complete ==="
    exit 0
fi

# --- Runtime validation ---
[[ -f "${ASSEMBLY}" ]] || { echo "ERROR: assembly not found: ${ASSEMBLY}" >&2; exit 1; }
for SIF in "${METABAT2_SIF}" "${MAXBIN2_SIF}" "${CONCOCT_SIF}" "${DASTOOL_SIF}"; do
    [[ -f "${SIF}" ]] || { echo "ERROR: container not found: ${SIF}" >&2; exit 1; }
done

module load StdEnv/2023 samtools/1.18 minimap2/2.28 apptainer seqkit/2.5.1

# Bind SLURM_TMPDIR (BAMs, intermediates), /project (assembly, output), /scratch (raw reads).
# Redundant if DRAC's apptainer.conf already binds /project or /scratch.
export APPTAINER_BINDPATH="${SLURM_TMPDIR},/project,/scratch"

# SLURM_TMPDIR: local NVMe SSD - fast for BAM sort, auto-cleaned at job end
STAGE="${SLURM_TMPDIR}/binning_${COW}_${TYPE}"
BAM_DIR="${STAGE}/bam"
mkdir -p "${BAM_DIR}"

# Preflight: verify each container can see the assembly (/project) and SLURM_TMPDIR
# before spending 18+ min on mapping only to fail at the first container call.
touch "${STAGE}/.preflight"
echo "Running container preflight checks..."
for SIF in "${METABAT2_SIF}" "${CONCOCT_SIF}" "${MAXBIN2_SIF}" "${DASTOOL_SIF}"; do
    apptainer exec "${SIF}" ls "${ASSEMBLY}" "${STAGE}/.preflight" >/dev/null 2>&1 \
        || { echo "PREFLIGHT FAIL: $(basename "${SIF}") cannot see assembly or STAGE" \
                  "— check APPTAINER_BINDPATH (currently: ${APPTAINER_BINDPATH})" >&2; exit 1; }
done
echo "Preflight passed: all containers see assembly and SLURM_TMPDIR"

# --- Read-back mapping: reads -> sorted, indexed BAMs ---
# CEMG plates are mapped sequentially to keep peak memory bounded
# (concurrent minimap2 at 32 threads each would exceed 128G for large CEMG assemblies).
BAM_LIST=()

if [[ "${TYPE}" == "RF" ]]; then
    R1="${PROJECT}/results/host_removed/${COW}/${COW}_dehosted_R1.fastq.gz"
    R2="${PROJECT}/results/host_removed/${COW}/${COW}_dehosted_R2.fastq.gz"
    [[ -f "${R1}" ]] || { echo "ERROR: dehosted R1 not found: ${R1}" >&2; exit 1; }
    [[ -f "${R2}" ]] || { echo "ERROR: dehosted R2 not found: ${R2}" >&2; exit 1; }
    BAM="${BAM_DIR}/${COW}_RF.bam"
    echo "Mapping RF reads → ${BAM}"
    minimap2 -ax sr -t 32 "${ASSEMBLY}" "${R1}" "${R2}" \
        | samtools sort --threads 8 -m 4G -T "${STAGE}/sort_tmp" -o "${BAM}"
    samtools index "${BAM}"
    BAM_LIST+=("${BAM}")
else
    for R1 in "${READS_DIR}/${COW}_"*"_QC_trimmed_R1.fastq.gz"; do
        [[ -e "$R1" ]] || { echo "ERROR: no CEMG reads matched for ${COW}" >&2; exit 1; }
        base=$(basename "${R1}" _QC_trimmed_R1.fastq.gz)
        [[ "${base}" == "C5_FAA" ]] && { echo "Skipping excluded library: ${base}"; continue; }
        R2="${R1/_R1.fastq.gz/_R2.fastq.gz}"
        [[ -f "${R2}" ]] || { echo "ERROR: R2 missing for ${R1}" >&2; exit 1; }
        BAM="${BAM_DIR}/${base}.bam"
        echo "Mapping plate: ${base}"
        minimap2 -ax sr -t 32 "${ASSEMBLY}" "${R1}" "${R2}" \
            | samtools sort --threads 8 -m 4G -T "${STAGE}/sort_tmp_${base}" -o "${BAM}"
        samtools index "${BAM}"
        BAM_LIST+=("${BAM}")
    done
fi

[[ "${#BAM_LIST[*]}" -gt 0 ]] || { echo "ERROR: no BAMs produced" >&2; exit 1; }
echo "Mapped ${#BAM_LIST[*]} sample(s): $(date)"

# --- jgi_summarize_bam_contig_depths ---
# Produces depth matrix shared by all three binners.
# Columns: contigName contigLen totalAvgDepth bam0 bam0-var bam1 bam1-var ...
DEPTH="${STAGE}/depth.txt"
echo "Computing contig depths..."
apptainer exec "${METABAT2_SIF}" \
    jgi_summarize_bam_contig_depths --outputDepth "${DEPTH}" ${BAM_LIST[*]}

# --- Per-sample abundance files for MaxBin2 ---
# CEMG: -abund_list (list of per-plate files); RF: -abund (single file).
# MaxBin2 -abund_list with a one-entry file is not reliable in all versions.
ABUND_DIR="${STAGE}/maxbin2_abund"
mkdir -p "${ABUND_DIR}"
ABUND_LIST_FILE="${STAGE}/abund_list.txt"
> "${ABUND_LIST_FILE}"
N_BAMS=${#BAM_LIST[*]}
for (( i=0; i<N_BAMS; i++ )); do
    COL=$(( 4 + i * 2 ))    # depth columns are at 4, 6, 8, ... (var columns interleaved)
    ABUND_FILE="${ABUND_DIR}/sample_${i}.txt"
    awk -v col="${COL}" 'NR>1 {print $1"\t"$col}' "${DEPTH}" > "${ABUND_FILE}"
    echo "${ABUND_FILE}" >> "${ABUND_LIST_FILE}"
done

# --- CONCOCT pre-processing ---
# cut_up_fasta.py chunks contigs > 10kb into 10kb pieces for better signal;
# contigs shorter than 10kb are passed through unchanged (most contigs for these assemblies).
CONCOCT_DIR="${STAGE}/concoct"
CONCOCT_OUT="${CONCOCT_DIR}/output"
CONCOCT_BINS="${CONCOCT_DIR}/bins"
mkdir -p "${CONCOCT_OUT}" "${CONCOCT_BINS}"
CONTIGS_10K="${CONCOCT_DIR}/contigs_10K.fa"
BED_10K="${CONCOCT_DIR}/contigs_10K.bed"
COV_TABLE="${CONCOCT_DIR}/coverage_table.tsv"

# RF: 2.4M-contig assembly (N50 434bp) would make concoct_coverage_table.py
# extremely slow on all contigs. Filter to >=1kb for CONCOCT only;
# MetaBAT2 (--minContig 1500) and MaxBin2 have their own length gates.
if [[ "${TYPE}" == "RF" ]]; then
    CONCOCT_ASSEMBLY="${STAGE}/assembly_concoct.fa"
    seqkit seq -m 1000 "${ASSEMBLY}" -o "${CONCOCT_ASSEMBLY}"
    echo "CONCOCT input (>=1kb filter): $(grep -c '^>' "${CONCOCT_ASSEMBLY}") contigs"
else
    CONCOCT_ASSEMBLY="${ASSEMBLY}"
fi

echo "Chunking assembly for CONCOCT..."
apptainer exec "${CONCOCT_SIF}" \
    cut_up_fasta.py "${CONCOCT_ASSEMBLY}" -c 10000 -o 0 --merge_last -b "${BED_10K}" \
    > "${CONTIGS_10K}"

echo "Building CONCOCT coverage table..."
apptainer exec "${CONCOCT_SIF}" \
    concoct_coverage_table.py "${BED_10K}" ${BAM_LIST[*]} > "${COV_TABLE}"

# --- Three binners in parallel ---
# Thread allocation (32 total): MetaBAT2=8, MaxBin2=12, CONCOCT=12.
# MetaBAT2 is mostly I/O-bound after depth.txt is ready; extra threads go to MaxBin2/CONCOCT.
METABAT2_DIR="${STAGE}/metabat2"
MAXBIN2_DIR="${STAGE}/maxbin2"
mkdir -p "${METABAT2_DIR}" "${MAXBIN2_DIR}"

echo "Launching MetaBAT2, MaxBin2, CONCOCT in parallel: $(date)"

apptainer exec "${METABAT2_SIF}" \
    metabat2 -i "${ASSEMBLY}" -a "${DEPTH}" \
    -o "${METABAT2_DIR}/bin" -t 8 --minContig 1500 \
    > "${STAGE}/metabat2.log" 2>&1 &
PID_METABAT=$!

# RF: single BAM -> -abund <file>; CEMG: multi-plate -> -abund_list <list-file>.
if [[ "${TYPE}" == "RF" ]]; then
    MAXBIN2_ABUND_ARG=(-abund "${ABUND_DIR}/sample_0.txt")
else
    MAXBIN2_ABUND_ARG=(-abund_list "${ABUND_LIST_FILE}")
fi
apptainer exec "${MAXBIN2_SIF}" \
    run_MaxBin.pl -contig "${ASSEMBLY}" \
    ${MAXBIN2_ABUND_ARG[*]} \
    -out "${MAXBIN2_DIR}/bin" -thread 12 \
    > "${STAGE}/maxbin2.log" 2>&1 &
PID_MAXBIN=$!

apptainer exec "${CONCOCT_SIF}" \
    concoct --composition_file "${CONTIGS_10K}" \
    --coverage_file "${COV_TABLE}" \
    -b "${CONCOCT_OUT}/" --threads 12 \
    > "${STAGE}/concoct.log" 2>&1 &
PID_CONCOCT=$!

# Wait for all three; collect all exit codes before aborting so all errors are visible.
FAIL=0
wait "${PID_METABAT}" || { echo "ERROR: MetaBAT2 failed — see log below" >&2; FAIL=1; }
wait "${PID_MAXBIN}"  || { echo "ERROR: MaxBin2 failed — see log below" >&2;  FAIL=1; }
wait "${PID_CONCOCT}" || { echo "ERROR: CONCOCT failed — see log below" >&2;  FAIL=1; }
if [[ "$FAIL" -ne 0 ]]; then
    echo "--- metabat2.log ---" >&2; cat "${STAGE}/metabat2.log" >&2
    echo "--- maxbin2.log ---"  >&2; cat "${STAGE}/maxbin2.log"  >&2
    echo "--- concoct.log ---"  >&2; cat "${STAGE}/concoct.log"  >&2
    exit 1
fi
echo "All three binners completed: $(date)"

# --- CONCOCT post-processing ---
# clustering_gt1000.csv: CONCOCT's default output with --length_threshold 1000 (bp).
echo "Merging CONCOCT clusters..."
apptainer exec "${CONCOCT_SIF}" \
    merge_cutup_clustering.py "${CONCOCT_OUT}/clustering_gt1000.csv" \
    > "${CONCOCT_OUT}/clustering_merged.csv"

apptainer exec "${CONCOCT_SIF}" \
    extract_fasta_bins.py "${ASSEMBLY}" "${CONCOCT_OUT}/clustering_merged.csv" \
    --output_path "${CONCOCT_BINS}"

# --- contig2bin tables for DAS_Tool ---
# MetaBAT2 emits .fa; MaxBin2 emits .fasta; CONCOCT extract_fasta_bins.py emits .fa.
DASTOOL_DIR="${STAGE}/dastool"
DASTOOL_OUT="${DASTOOL_DIR}/output"
mkdir -p "${DASTOOL_DIR}" "${DASTOOL_OUT}"

echo "Building contig2bin tables..."
apptainer exec "${DASTOOL_SIF}" \
    Fasta_to_Contig2Bin.sh -i "${METABAT2_DIR}" -e fa    > "${DASTOOL_DIR}/metabat2.tsv"
apptainer exec "${DASTOOL_SIF}" \
    Fasta_to_Contig2Bin.sh -i "${MAXBIN2_DIR}"  -e fasta  > "${DASTOOL_DIR}/maxbin2.tsv"
apptainer exec "${DASTOOL_SIF}" \
    Fasta_to_Contig2Bin.sh -i "${CONCOCT_BINS}" -e fa    > "${DASTOOL_DIR}/concoct.tsv"

# --- Checkpoint: copy bins and contig2bin tables to /project before DAS_Tool ---
# If DAS_Tool fails, salloc Phase 2 can run DAS_Tool directly against these files
# without re-running the 1h45m mapping + binning phase.
CKPT="${BIN_OUT}/checkpoint"
mkdir -p "${CKPT}"
echo "Checkpointing bin FASTAs and contig2bin tables to ${CKPT}..."
cp -r "${METABAT2_DIR}"             "${CKPT}/metabat2"
cp -r "${MAXBIN2_DIR}"              "${CKPT}/maxbin2"
cp -r "${CONCOCT_BINS}"             "${CKPT}/concoct"
cp    "${DASTOOL_DIR}/metabat2.tsv" "${CKPT}/metabat2.tsv"
cp    "${DASTOOL_DIR}/maxbin2.tsv"  "${CKPT}/maxbin2.tsv"
cp    "${DASTOOL_DIR}/concoct.tsv"  "${CKPT}/concoct.tsv"
echo "${ASSEMBLY}" > "${CKPT}/assembly.txt"
echo "Checkpoint complete: $(date)"

# --- DAS_Tool consolidation ---
echo "Running DAS_Tool..."
apptainer exec "${DASTOOL_SIF}" \
    DAS_Tool \
    -i "${DASTOOL_DIR}/metabat2.tsv,${DASTOOL_DIR}/maxbin2.tsv,${DASTOOL_DIR}/concoct.tsv" \
    -l metabat2,maxbin2,concoct \
    -c "${ASSEMBLY}" \
    -o "${DASTOOL_OUT}/das_tool" \
    --write_bins --threads 32 \
    > "${STAGE}/dastool.log" 2>&1

echo "DAS_Tool complete: $(date)"

# --- Copy results to /project (persistent) ---
mkdir -p "${BIN_OUT}"
echo "Copying results to ${BIN_OUT}..."
cp    "${DEPTH}"                   "${BIN_OUT}/depth.txt"
cp -r "${METABAT2_DIR}"            "${BIN_OUT}/metabat2"
cp -r "${MAXBIN2_DIR}"             "${BIN_OUT}/maxbin2"
cp -r "${CONCOCT_BINS}"            "${BIN_OUT}/concoct"
cp -r "${CONCOCT_OUT}"             "${BIN_OUT}/concoct_output"
cp -r "${DASTOOL_OUT}"             "${BIN_OUT}/dastool"
cp    "${STAGE}/metabat2.log"      "${BIN_OUT}/metabat2.log"
cp    "${STAGE}/maxbin2.log"       "${BIN_OUT}/maxbin2.log"
cp    "${STAGE}/concoct.log"       "${BIN_OUT}/concoct.log"
cp    "${STAGE}/dastool.log"       "${BIN_OUT}/dastool.log"

echo "Binning complete: $(date)"
echo "Output: ${BIN_OUT}"

echo "$(date +%Y-%m-%d) Binning ${COW} ${TYPE}: SUCCESS | output: ${BIN_OUT}" \
    >> "${PROJECT}/metadata/run_log.md"
