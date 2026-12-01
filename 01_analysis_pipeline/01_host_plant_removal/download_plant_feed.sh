#!/bin/bash
# Run on login node: nohup bash download_plant_feed.sh > download_plant_feed.log 2>&1 &
set -euo pipefail

PLANT_DIR=${DB_DIR}/plant_feed
RAW_DIR=${PLANT_DIR}/raw
mkdir -p "${RAW_DIR}"
cd "${PLANT_DIR}"

LOG() { echo "[$(date +%H:%M:%S)] $*"; }

LOG "=== Plant feed reference download starting ==="

# ── Nuclear genomes ──────────────────────────────────────────────
declare -A NUCLEAR_URLS=(
["CORN"]="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/167/145/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_genomic.fna.gz"
["BARLEY"]="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/904/849/725/GCF_904849725.1_MorexV3_pseudomolecules_assembly/GCF_904849725.1_MorexV3_pseudomolecules_assembly_genomic.fna.gz"
["SOYBEAN"]="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/004/515/GCF_000004515.6_Glycine_max_v4.0/GCF_000004515.6_Glycine_max_v4.0_genomic.fna.gz"
["CANOLA"]="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/020/379/485/GCF_020379485.1_Da-Ae/GCF_020379485.1_Da-Ae_genomic.fna.gz"
["ALFALFA"]="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/054/883/285/GCA_054883285.1_ASM5488328v1/GCA_054883285.1_ASM5488328v1_genomic.fna.gz"
)

LOG "--- Downloading nuclear genomes ---"
for TAG in CORN BARLEY SOYBEAN CANOLA ALFALFA; do
    URL="${NUCLEAR_URLS[$TAG]}"
    FNAME="${RAW_DIR}/${TAG}_genomic.fna.gz"
    if [[ -f "${FNAME}" && -s "${FNAME}" ]]; then
        LOG "${TAG}: already exists ($(du -sh ${FNAME} | cut -f1)), skipping"
    else
        LOG "${TAG}: downloading from ${URL##*/}..."
        wget -c -q --show-progress -O "${FNAME}" "${URL}" \
            && LOG "${TAG}: OK ($(du -sh ${FNAME} | cut -f1))" \
            || { LOG "${TAG}: DOWNLOAD FAILED"; exit 1; }
    fi
done

# ── Organelle sequences via eutils efetch ─────────────────────────
# accession -> SPECIES_TAG
declare -A ORGANELLE_ACCS=(
["NC_002762.1"]="WHEAT_CP"
["PZ247814.1"]="WHEAT_MT"
["NC_009950.1"]="RYEGRASS_LP_CP"
["PP484614.1"]="RYEGRASS_LM_CP"
["MK336398.1"]="OAT_CP"
["NC_021761.1"]="RYE_CP"
["PP035771.1"]="RYE_MT"
["NC_067044.1"]="TIMOTHY_CP"
["PP098517.1"]="SORGHUM_CP"
["NC_008360.1"]="SORGHUM_MT"
)

EFETCH_BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

LOG "--- Downloading organelle sequences ---"
for ACC in ${!ORGANELLE_ACCS[*]}; do
    TAG="${ORGANELLE_ACCS[$ACC]}"
    FNAME="${RAW_DIR}/${TAG}_${ACC}.fna"
    if [[ -f "${FNAME}" && -s "${FNAME}" ]]; then
        LOG "${TAG} (${ACC}): already exists, skipping"
    else
        LOG "${TAG} (${ACC}): fetching..."
        wget -q -O "${FNAME}" \
            "${EFETCH_BASE}?db=nucleotide&id=${ACC}&rettype=fasta&retmode=text" \
            && LOG "${TAG}: OK ($(wc -c < ${FNAME}) bytes)" \
            || { LOG "${TAG}: DOWNLOAD FAILED"; exit 1; }
        sleep 0.4  # NCBI courtesy rate limit
    fi
done

# ── Concatenate with species tags ─────────────────────────────────
LOG "--- Concatenating with species tags ---"
COMBINED="${PLANT_DIR}/plant_feed_combined.fna"
> "${COMBINED}"

# Nuclear genomes: tag + decompress
for TAG in CORN BARLEY SOYBEAN CANOLA ALFALFA; do
    LOG "  Tagging ${TAG}..."
    zcat "${RAW_DIR}/${TAG}_genomic.fna.gz" \
        | sed "s/^>/>PLANT_${TAG}__/" >> "${COMBINED}"
done

# Organelle sequences
for ACC in ${!ORGANELLE_ACCS[*]}; do
    TAG="${ORGANELLE_ACCS[$ACC]}"
    LOG "  Tagging ${TAG}..."
    sed "s/^>/>PLANT_${TAG}__/" "${RAW_DIR}/${TAG}_${ACC}.fna" >> "${COMBINED}"
done

LOG "Combined FASTA: $(du -sh ${COMBINED})"
LOG "Sequence count: $(grep -c '^>' ${COMBINED})"

LOG "=== Download and concatenation complete. Ready for minimap2 indexing. ==="
LOG "Next step: sbatch scripts/04_build_plant_index.sh"
