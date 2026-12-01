A=${PROJECT_DIR}/results/annotation/dram
O=${WORK_DIR}/cemg_a2_vfa
mkdir -p $O
cd $A
ls -d */ | tr -d / > $O/genomes.txt
wc -l < $O/genomes.txt
: > $O/dram_ko_long.tsv
while read g; do
  nice -n 19 ionice -c3 awk -F'\t' -v g=$g 'NR==1{for(i=1;i<=NF;i++) if($i=="ko_id") k=i; if(!k){print "NOKOCOL",g > "/dev/stderr"; exit 1}; next} {n++; if($k!=""){split($k,a,","); for(j in a) c[a[j]]++}} END{print g"\t__n_genes__\t"n; for(x in c) print g"\t"x"\t"c[x]}' $g/annotations.tsv >> $O/dram_ko_long.tsv
done < $O/genomes.txt
wc -l $O/dram_ko_long.tsv
grep -c __n_genes__ $O/dram_ko_long.tsv
gzip -f $O/dram_ko_long.tsv
md5sum $O/dram_ko_long.tsv.gz ${DB_DIR}/dram/kofam_ko_list.tsv
ls -la $O
