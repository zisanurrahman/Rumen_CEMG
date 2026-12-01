#!/bin/bash
# =============================================================================
# 15_rf_tag_checkm2.sh - Rumen CEMG 2026 (step 2: tag RF bins + CheckM2)
# -----------------------------------------------------------------------------
# Tags RF provenance C{n}_RF_ (scaffold headers + bin headers + bin filenames),
# gathers all 9 cows' production DAS_Tool bins into catalog/rf_tagged_bins/, runs
# ONE CheckM2 -> catalog/rf_genomeInfo.csv, reports per-cow RF MAG yields.
#
# Usage:  sbatch --job-name=rf_tag_ckm2 15_rf_tag_checkm2.sh
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=8:00:00
#SBATCH --output=${PROJECT_DIR}/logs/rftag_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/rftag_%x_%j.err

set -euo pipefail
source "${PROJECT_DIR}/scripts/00_setup_paths.sh"

THREADS="${SLURM_CPUS_PER_TASK:-32}"
RF_TAGGED_BINS="${CATALOG}/rf_tagged_bins"
RF_TAGGED_SCAF="${CATALOG}/rf_tagged_scaffolds"
RF_CKM="${CATALOG}/rf_checkm2"
RF_GINFO="${CATALOG}/rf_genomeInfo.csv"
RF_BIN_MAN="${CATALOG}/manifest/rf_bin_provenance.tsv"
STAGE="${SLURM_TMPDIR:-/tmp}/rftag_$$"

echo "=== step 2: tag RF bins + CheckM2 ==="; echo "Started: $(date)"
ensure_apptainer; module load StdEnv/2023 seqkit/2.5.1 2>/dev/null || true
rm -rf "${RF_TAGGED_BINS}" "${RF_TAGGED_SCAF}" "${RF_CKM}"
mkdir -p "${RF_TAGGED_BINS}" "${RF_TAGGED_SCAF}" "${RF_CKM}" "${STAGE}" "${CATALOG}/manifest"
printf "tagged_bin\tcow\tsource_binner\tn_contigs\tcompleteness\tcontamination\n" > "${RF_BIN_MAN}"

TOT=0
for cow in C1 C2 C3 C4 C5 C6 C7 C8 C9; do
  PFX="${cow}_RF_"
  BD="${PROJECT}/results/bins/rf_diffcov/${cow}_spades/dastool/das_tool_DASTool_bins"
  SCAF="${PROJECT}/results/assemblies/rf_per_cow/${cow}/scaffolds.fasta"
  [[ -d "${BD}" ]] || die "missing RF bins for ${cow}: ${BD}"
  # tag scaffolds (header prefix)
  [[ -f "${SCAF}" ]] && awk -v p="${PFX}" '/^>/{print ">" p substr($0,2); next}{print}' "${SCAF}" > "${RF_TAGGED_SCAF}/${cow}_RF.scaffolds.fasta"
  # tag bins (header + filename)
  nb=0
  for b in "${BD}"/*.fa; do
    [[ -e "$b" ]] || continue
    base="$(basename "$b")"; out="${RF_TAGGED_BINS}/${PFX}${base}"
    awk -v p="${PFX}" '/^>/{print ">" p substr($0,2); next}{print}' "$b" > "$out"
    case "$base" in concoct*)bn=concoct;; maxbin2*)bn=maxbin2;; metabat2*)bn=metabat2;; *)bn=unknown;; esac
    printf "%s\t%s\t%s\t%s\tpending\tpending\n" "${PFX}${base%.fa}" "$cow" "$bn" "$(grep -c '^>' "$out")" >> "${RF_BIN_MAN}"
    nb=$((nb+1))
  done
  echo "  ${cow}: ${nb} RF bins tagged"; TOT=$((TOT+nb))
done
echo "TOTAL RF bins: ${TOT}"
[[ "${TOT}" -gt 0 ]] || die "no RF bins tagged"

container_preflight "${C_CHECKM2}" "${RF_TAGGED_BINS}" "${CHECKM2_DB}"
echo "Running CheckM2 on ${TOT} RF bins..."
app "${C_CHECKM2}" checkm2 predict --input "${RF_TAGGED_BINS}" --extension .fa \
    --output-directory "${RF_CKM}" --database_path "${CHECKM2_DB}" --tmpdir "${STAGE}" --threads "${THREADS}" --force

QR="${RF_CKM}/quality_report.tsv"; [[ -f "${QR}" ]] || die "CheckM2 no report"
echo "genome,completeness,contamination" > "${RF_GINFO}"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="Name")n=i;if($i=="Completeness")c=i;if($i=="Contamination")k=i};next} n&&c&&k{print $n".fa" "," $c "," $k}' "${QR}" >> "${RF_GINFO}"
# back-fill provenance
awk -F'\t' 'NR==FNR{if(FNR==1){for(i=1;i<=NF;i++){if($i=="Name")n=i;if($i=="Completeness")c=i;if($i=="Contamination")k=i};next} comp[$n]=$c;cont[$n]=$k;next}
  BEGIN{OFS="\t"} FNR==1{print;next} {if($1 in comp){$5=comp[$1];$6=cont[$1]}print}' "${QR}" "${RF_BIN_MAN}" > "${RF_BIN_MAN}.tmp" && mv "${RF_BIN_MAN}.tmp" "${RF_BIN_MAN}"

echo ""; echo "=== PER-COW RF MAG YIELD (CheckM2) ==="
awk -F',' 'NR>1{split($1,a,"_RF_"); cow=a[1]; n[cow]++; if($2>=90&&$3<=5){hq[cow]++} else if($2>=50&&$3<=10){mq[cow]++}}
  END{tn=thq=tmq=0; for(c in n){printf "  %s: %d bins  HQ=%d  MQ=%d  pass-floor=%d\n",c,n[c],hq[c]+0,mq[c]+0,hq[c]+mq[c]+0; tn+=n[c];thq+=hq[c];tmq+=mq[c]}
       printf "TOTAL RF: %d bins  HQ=%d  MQ=%d  pass-floor=%d\n",tn,thq,tmq,thq+tmq}' "${RF_GINFO}" | sort
echo "RF genomeInfo: ${RF_GINFO} ($(($(wc -l < "${RF_GINFO}")-1)) rows)"
echo "Done: $(date)"
echo "$(date +%Y-%m-%d) step2 RF tag+CheckM2: ${TOT} RF bins -> rf_genomeInfo.csv" >> "${PROJECT}/metadata/run_log.md"
