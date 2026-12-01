#!/bin/bash
# Assemble CEMG_VIROME_REPORT.md from whatever stage summaries exist (robust to partial completion).
source ${WORK_DIR}/virome_cemg/PATHS.env
R=$WORK/CEMG_VIROME_REPORT.md
mk(){ [ -e "$1" ] && echo "DONE" || echo "PENDING/SKIPPED"; }
{
echo "# CEMG VIROME REPORT"
echo "_generated $(date)_"
echo
echo "## Stage status"
echo "- A build vOTUs: $(mk $WORK/checkv_votu/.confidence_done)"
echo "- B co-cluster:  $(mk $WORK/combined/.done)"
echo "- C abundance:   $(mk $WORK/abundance/votu_abundance_matrix.tsv)"
echo "- D H1/H2 figs:  $(mk $WORK/deliverables/fig_H1_diversity.pdf)"
echo "- E host (CRISPR/prophage): $(mk $WORK/host/.e1_done)"
echo "- E host (iPHoP): $(mk $WORK/logs/iphop_array_jobid.txt) (long pole, 2-day walltime)"
echo "- F taxonomy:    $(mk $WORK/taxonomy/.done)"
echo "- F lifestyle:   $(mk $WORK/lifestyle/.done)"
echo
echo "## KEY DECISION — reassembly gate (Stage A medium+ vs RF 0.44%)"
[ -f $WORK/checkv_votu/STAGE_A_SUMMARY.txt ] && sed 's/^/    /' $WORK/checkv_votu/STAGE_A_SUMMARY.txt || echo "    (pending Stage A)"
echo
echo "## H1/H2 (Stage B assembly-tag + Stage D read-mapping + Stage D detail)"
[ -f $WORK/combined/STAGE_B_SUMMARY.txt ] && { echo "### Stage B (assembly-based source tags)"; sed 's/^/    /' $WORK/combined/STAGE_B_SUMMARY.txt; }
[ -f $WORK/abundance/STAGE_C_SUMMARY.txt ] && { echo "### Stage C (read-mapping detection)"; sed 's/^/    /' $WORK/abundance/STAGE_C_SUMMARY.txt; }
[ -f $WORK/deliverables/STAGE_D_SUMMARY.txt ] && { echo "### Stage D (H1 diversity + H2 differential coverage)"; sed 's/^/    /' $WORK/deliverables/STAGE_D_SUMMARY.txt; }
echo
echo "## Host prediction"
[ -f $WORK/host/STAGE_E_SUMMARY.txt ] && sed 's/^/    /' $WORK/host/STAGE_E_SUMMARY.txt || echo "    (pending)"
echo
echo "## Taxonomy + lifestyle"
[ -f $WORK/taxonomy/STAGE_F_TAX_SUMMARY.txt ] && sed 's/^/    /' $WORK/taxonomy/STAGE_F_TAX_SUMMARY.txt
[ -f $WORK/lifestyle/STAGE_F_LIFE_SUMMARY.txt ] && sed 's/^/    /' $WORK/lifestyle/STAGE_F_LIFE_SUMMARY.txt
echo
echo "## Deliverables (in $WORK/deliverables and checkv_votu/combined/host/taxonomy/lifestyle)"
ls -la $WORK/deliverables/ 2>/dev/null | sed 's/^/    /'
} > "$R"
cp "$R" "$WORK/deliverables/CEMG_VIROME_REPORT.md" 2>/dev/null || true
echo "wrote $R"
