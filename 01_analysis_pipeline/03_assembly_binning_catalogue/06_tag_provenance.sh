#!/bin/bash
# =============================================================================
# 06_tag_provenance.sh - Rumen CEMG 2026  (STEP 1: provenance tagging)
# -----------------------------------------------------------------------------
# Tags provenance at the ASSEMBLY (scaffold) level so binned AND unbinned contigs
# both inherit the cow + sample-type prefix, then applies the SAME deterministic
# rule to the existing DAS_Tool bins (headers + filenames). Builds the unbinned
# >=10kb mobilome-staging track (per-cow -> pooled -> size-balanced chunks) and
# the master provenance manifests.
#
# Tagging rule (identical everywhere):  >NODE_x...  ->  >C{n}_CEMG_NODE_x...
#   - scaffolds.fasta headers
#   - bin FASTA headers  AND  bin filenames  (C{n}_CEMG_<binname>.fa)
#   - unbinned contigs (so cross-cow pooling stays traceable by contig name)
#
# Non-destructive: only writes under ${CATALOG}; never edits the source
# assemblies/bins. Idempotent (clears its own outputs first).
#
# Usage:  sbatch --job-name=tag_prov 06_tag_provenance.sh
# Env override:  CHUNKS=<N> (size-balanced unbinned chunks; default 20)
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=${PROJECT_DIR}/logs/tag_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/tag_%x_%j.err

set -euo pipefail
source "${PROJECT_DIR}/scripts/00_setup_paths.sh"

MIN_UNBINNED=10000
CHUNKS="${CHUNKS:-20}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

TAGGED_SCAF="${CATALOG}/tagged_scaffolds"
TAGGED_BINS="${CATALOG}/tagged_bins"
UNB_COW="${CATALOG}/unbinned_10kb/per_cow"
UNB_POOL="${CATALOG}/unbinned_10kb/pooled"
UNB_CHUNK="${CATALOG}/unbinned_10kb/chunks"
MAN="${CATALOG}/manifest"
WORK="${SLURM_TMPDIR:-/tmp}/tag_prov_$$"

cleanup(){ rm -rf "${WORK}" 2>/dev/null || true; }
trap cleanup EXIT

echo "=== STEP 1: provenance tagging ==="
echo "Started : $(date)"
echo "Host    : $(hostname)"
echo "Threads : ${THREADS} | min unbinned: ${MIN_UNBINNED} bp | chunks: ${CHUNKS}"
load_host_tools

# Fresh outputs (idempotent re-run)
rm -rf "${TAGGED_SCAF}" "${TAGGED_BINS}" "${CATALOG}/unbinned_10kb" "${MAN}"
mkdir -p "${TAGGED_SCAF}" "${TAGGED_BINS}" "${UNB_COW}" "${UNB_POOL}" "${UNB_CHUNK}" "${MAN}" "${WORK}"

CONTIG_MAN="${MAN}/contig_provenance.tsv"
BIN_MAN="${MAN}/bin_provenance.tsv"
printf "tagged_contig\tcow\tsample_type\tstatus\ttagged_bin\n" > "${CONTIG_MAN}"
printf "tagged_bin\tcow\tsource_binner\tn_contigs\tcompleteness\tcontamination\n" > "${BIN_MAN}"

TOTAL_BINS=0
for cow in ${COWS}; do
  echo ""; echo "----- ${cow} -----"
  PFX="${cow}_CEMG_"
  SCAF="${ASM_DIR}/${cow}/scaffolds.fasta"
  BINDIR="$(cemg_dastool_bins_dir "${cow}")"
  C2B="$(cemg_dastool_prefix "${cow}")_contig2bin.tsv"
  [[ -f "${SCAF}" ]] || die "missing scaffolds: ${SCAF}"
  [[ -d "${BINDIR}" ]] || die "missing bins dir: ${BINDIR}"
  [[ -f "${C2B}" ]]  || die "missing contig2bin: ${C2B}"

  # 1) Tag scaffolds (header prefix only; sequence untouched)
  awk -v p="${PFX}" '/^>/{print ">" p substr($0,2); next} {print}' \
      "${SCAF}" > "${TAGGED_SCAF}/${cow}_CEMG.scaffolds.fasta"

  # 2) Tag bins: same prefix on headers AND filename
  nb=0
  for b in "${BINDIR}"/*.fa; do
    base="$(basename "$b")"                       # e.g. concoct_133.fa
    out="${TAGGED_BINS}/${PFX}${base}"            # C1_CEMG_concoct_133.fa
    awk -v p="${PFX}" '/^>/{print ">" p substr($0,2); next} {print}' "$b" > "$out"
    stem="${PFX}${base%.fa}"
    case "$base" in
      concoct*)  binner="concoct"  ;;
      maxbin2*)  binner="maxbin2"  ;;
      metabat2*) binner="metabat2" ;;
      *)         binner="unknown"  ;;
    esac
    ncon=$(grep -c '^>' "$out")
    printf "%s\t%s\t%s\t%s\tpending\tpending\n" "$stem" "$cow" "$binner" "$ncon" >> "${BIN_MAN}"
    nb=$((nb+1))
  done
  echo "  tagged bins: ${nb}"
  TOTAL_BINS=$((TOTAL_BINS+nb))

  # 3) contig->bin rows for binned contigs (apply identical prefix to contig + bin)
  awk -v p="${PFX}" -v cow="${cow}" 'BEGIN{FS=OFS="\t"}
       {print p $1, cow, "CEMG", "binned", p $2}' "${C2B}" >> "${CONTIG_MAN}"

  # 4) Unbinned track: scaffolds contigs not in any bin, >= MIN_UNBINNED, then tag.
  cut -f1 "${C2B}" | sort -u > "${WORK}/${cow}_binned.txt"
  seqkit grep -j "${THREADS}" -v -f "${WORK}/${cow}_binned.txt" "${SCAF}" \
    | seqkit seq -j "${THREADS}" -m "${MIN_UNBINNED}" \
    | awk -v p="${PFX}" '/^>/{print ">" p substr($0,2); next} {print}' \
    > "${UNB_COW}/${cow}_CEMG.unbinned10kb.fasta"
  # unbinned contig manifest rows
  grep '^>' "${UNB_COW}/${cow}_CEMG.unbinned10kb.fasta" \
    | sed 's/^>//' \
    | awk -v cow="${cow}" 'BEGIN{OFS="\t"}{print $1, cow, "CEMG", "unbinned", "NA"}' >> "${CONTIG_MAN}"
  nuc=$(grep -c '^>' "${UNB_COW}/${cow}_CEMG.unbinned10kb.fasta" || true)
  echo "  unbinned >=10kb contigs: ${nuc}"
done

echo ""; echo "TOTAL tagged bins = ${TOTAL_BINS}"

# 5) Pool unbinned across all cows
POOLED="${UNB_POOL}/all_cows.unbinned10kb.fasta"
cat "${UNB_COW}"/*_CEMG.unbinned10kb.fasta > "${POOLED}"
echo "pooled unbinned: $(grep -c '^>' "${POOLED}") contigs"

# 6) Size-balanced chunks (greedy longest-processing-time bin-packing by length)
seqkit fx2tab -j "${THREADS}" -n -i -l "${POOLED}" > "${WORK}/pooled_len.tsv"
python3 - "${WORK}/pooled_len.tsv" "${CHUNKS}" "${MAN}/unbinned_chunk_map.tsv" <<'PY'
import sys, heapq
inf, nch, outf = sys.argv[1], int(sys.argv[2]), sys.argv[3]
items = []
with open(inf) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < 2 or not p[1].isdigit():
            continue
        items.append((int(p[1]), p[0]))
items.sort(reverse=True)
heap = [(0, i) for i in range(nch)]
heapq.heapify(heap)
rows = []
for length, name in items:
    load, ci = heapq.heappop(heap)
    rows.append((name, ci))
    heapq.heappush(heap, (load + length, ci))
with open(outf, "w") as o:
    o.write("tagged_contig\tchunk\n")
    for name, ci in rows:
        o.write(f"{name}\t{ci:02d}\n")
loads = [l for l, _ in sorted(heap)]
print("chunk bp loads min/max/spread: %d / %d / %.2f%%" %
      (min(loads), max(loads), 100.0*(max(loads)-min(loads))/max(1, max(loads))),
      file=sys.stderr)
PY

# 7) Split pooled fasta into chunk files in one pass using the map
awk -v od="${UNB_CHUNK}" 'BEGIN{FS="\t"}
     FNR==NR{ if(FNR>1) m[$1]=$2; next }
     /^>/{ id=$0; sub(/^>/,"",id); sub(/[ \t].*/,"",id); out=od"/chunk_" m[id] ".fasta" }
     { print > out }' "${MAN}/unbinned_chunk_map.tsv" "${POOLED}"

echo ""; echo "=== chunk sizes (contigs / bp) ==="
for f in "${UNB_CHUNK}"/chunk_*.fasta; do
  [[ -e "$f" ]] || continue
  printf "%s\t%s contigs\t%s bp\n" "$(basename "$f")" \
    "$(grep -c '^>' "$f")" \
    "$(seqkit stats -T "$f" | awk 'NR==2{print $5}')"
done

# 8) Validation summary
echo ""; echo "=== VALIDATION ==="
echo "tagged scaffolds files : $(ls "${TAGGED_SCAF}"/*.fasta | wc -l) (expect 9)"
echo "tagged bin files       : $(ls "${TAGGED_BINS}"/*.fa | wc -l) (expect 827)"
echo "contig_provenance rows : $(($(wc -l < "${CONTIG_MAN}")-1))"
echo "  binned   : $(awk -F'\t' 'NR>1 && $4=="binned"'   "${CONTIG_MAN}" | wc -l)"
echo "  unbinned : $(awk -F'\t' 'NR>1 && $4=="unbinned"' "${CONTIG_MAN}" | wc -l)"
echo "bin_provenance rows    : $(($(wc -l < "${BIN_MAN}")-1)) (expect 827)"
echo "chunk files            : $(ls "${UNB_CHUNK}"/chunk_*.fasta 2>/dev/null | wc -l) (expect ${CHUNKS})"
echo ""
echo "Done: $(date)"
echo "$(date +%Y-%m-%d) STEP1 provenance tagging: ${TOTAL_BINS} bins tagged, unbinned->${CHUNKS} chunks, manifests in ${MAN}" >> "${PROJECT}/metadata/run_log.md"
