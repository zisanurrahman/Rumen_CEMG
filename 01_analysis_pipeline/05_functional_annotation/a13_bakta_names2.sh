B=${PROJECT_DIR}/results/annotation/bakta
L=${WORK_DIR}/cemg_a2_vfa/genomes.txt
n=0
while read g; do
  n=$((n+1))
  nice -n 19 awk -F'\t' -v g=$g '$2=="cds" && tolower($8) ~ /phosphate acetyltransferase|phosphotransacetylase|acetate kinase|propionate kinase|butyrate kinase|phosphate butyryltransferase|methylmalonyl-coa|propionyl-coa|propionyl coa|lactoyl-coa|acryl|butyryl-coa|propanediol dehydratase|diol dehydratase|glycerol dehydratase|propionaldehyde|phosphate propanoyltransferase|fumarate reductase|succinate dehydrogenase|succinyl-coa:|coa-transferase|coa transferase|3-hydroxybutyryl|3-hydroxyacyl-coa dehydrogenase|crotonase|enoyl-coa hydratase|electron transfer flavoprotein|acetyltransferase \(thiolase|acetyl-coa acetyltransferase|acetyl-coa c-acetyltransferase|acetyl-coa c-acyltransferase|thiolase|acetoacetyl-coa/ {c[$7"\t"$8]++} END{for(k in c) print "DATA\t"g"\t"k"\t"c[k]}' $B/$g/$g.tsv
done < $L
echo "GENOMES_READ $n"
