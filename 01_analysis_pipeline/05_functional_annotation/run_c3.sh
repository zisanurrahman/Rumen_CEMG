#!/bin/bash
# VFA route pipeline (run from the project root) with the final route rule r2 (vfa_routes.py default --rule_rev r2):
# the MMD-complex alternatives K20509+K23351 and K23351+K23352 (no alpha carboxyltransferase K01604) are not accepted.
set -euo pipefail
A=Revision_2026-11-18_A2
T=$A/tables/vfa_r2
BASE="--rule_rev r2 --ko $A/tables/vfa_routes/dram_ko_long.tsv.gz --kolist $A/tables/vfa_routes/kofam_ko_list.tsv --but $A/tables/vfa_routes/but_hits.tsv.gz --gapseq $A/tables/gapseq_long.tsv.gz --master Catalog/RumenCEMG_412reps_master.tsv --gunc Verification_Package_2026-11/14_gem_fba_gunc/gunc/GUNC_maxCSS_nucleotide.tsv"
U="$BASE --bakta $A/tables/vfa_routes/bakta_names_v2.tsv.gz --sens union"
mkdir -p $T $A/tables/vfa_union_sens_r2 $A/tables/vfa_routes_perturb_r2
# KOfam-only lower bound and union primary: freeze, then check against the frozen values
python3 $A/scripts/vfa_routes.py $BASE --out $T --freeze > $A/logs/c3_kofam_freeze.log
python3 $A/scripts/vfa_routes.py $BASE --out $T --expect $T/vfa_routes_expect.tsv > $A/logs/c3_kofam_check.log
python3 $A/scripts/vfa_routes.py $U --out $T --freeze > $A/logs/c3_union_freeze.log
python3 $A/scripts/vfa_routes.py $U --out $T --expect $T/vfa_routes_expect_sens-union.tsv > $A/logs/c3_union_check.log
# asserted counts; acetate and butyrate calls unchanged from rule c2
python3 - <<'PY'
import pandas as pd
A='Revision_2026-11-18_A2/tables'
def cnt(f):
    d=pd.read_csv(f,sep='\t'); return {(r.subset,r['product'],r.route):int(r.n_called) for _,r in d.iterrows()}
u2,k2=cnt(f'{A}/vfa_r2/vfa_routes_counts_sens-union.tsv'),cnt(f'{A}/vfa_r2/vfa_routes_counts.tsv')
u1,k1=cnt(f'{A}/vfa/vfa_routes_counts_sens-union.tsv'),cnt(f'{A}/vfa/vfa_routes_counts.tsv')
want={('all412','propionate','any'):35,('CEMG366','propionate','any'):35,('RF46','propionate','any'):0,('HQ134','propionate','any'):17}
for k,v in want.items(): assert u2[k]==v,(k,u2[k],v)
assert k2[('all412','propionate','any')]==19,k2[('all412','propionate','any')]
assert set(u1)==set(u2) and set(k1)==set(k2)
for k in u1:
    if k[1]!='propionate': assert u1[k]==u2[k] and k1[k]==k2[k],(k,u1[k],u2[k],k1[k],k2[k])
for k in [k for k in u1 if k[1]=='propionate' and k[2]!='succinate' and k[2]!='any']:
    assert u1[k]==u2[k] and k1[k]==k2[k],('non-succinate propionate route changed',k)
print('C3 ASSERTS OK: propionate 35 (CEMG 35, RF 0, HQ134 17), KOfam-only 19; acetate, butyrate and non-succinate routes unchanged')
PY
# excluded-name add-backs and joint-Frd sensitivity under r2
rm -f $A/tables/vfa_union_sens_r2/*
CLASSES=$(python3 -c "import sys; sys.path.insert(0,'$A/scripts'); import vfa_routes as v; print(' '.join(v.ADDBACK))")
ALL=""
for c in $CLASSES; do python3 $A/scripts/vfa_routes.py $U --add_back $c --out $A/tables/vfa_union_sens_r2 > $A/logs/c3_union_addback_$c.log; ALL="$ALL --add_back $c"; done
python3 $A/scripts/vfa_routes.py $U $ALL --out $A/tables/vfa_union_sens_r2 > $A/logs/c3_union_addback_ALL.log
python3 $A/scripts/vfa_routes.py $U --drop_joint_frd --out $A/tables/vfa_union_sens_r2 > $A/logs/c3_union_dropjointfrd.log
# perturbations: every one must make the check fail
for p in drop_bakta_names unknown_ko drop_genome drop_ko_K01026 but_any_hit swap_origin; do
  if python3 $A/scripts/vfa_routes.py $U --out $A/tables/vfa_routes_perturb_r2 --expect $T/vfa_routes_expect_sens-union.tsv --perturb $p > $A/logs/c3_union_perturb_$p.log 2>&1; then echo "PERTURBATION NOT DETECTED (union): $p"; exit 1; else echo "perturbation detected (union): $p"; fi
done
for p in unknown_ko drop_genome drop_ko_K01026 but_any_hit swap_origin; do
  if python3 $A/scripts/vfa_routes.py $BASE --out $A/tables/vfa_routes_perturb_r2 --expect $T/vfa_routes_expect.tsv --perturb $p > $A/logs/c3_kofam_perturb_$p.log 2>&1; then echo "PERTURBATION NOT DETECTED (KOfam): $p"; exit 1; else echo "perturbation detected (KOfam): $p"; fi
done
# rule check: the rule-c2 frozen values must fail under r2
if python3 $A/scripts/vfa_routes.py $U --out $A/tables/vfa_routes_perturb_r2 --expect $A/tables/vfa/vfa_routes_expect_sens-union.tsv > $A/logs/c3_r2_vs_c2_expect.log 2>&1; then echo "r2 reproduces C2 values: rule change had no effect"; exit 1; else echo "r2 differs from C2 frozen values (expected)"; fi
# final table and outputs
python3 $A/scripts/vfa_final.py --union $T/vfa_calls_v15_routes_sens-union.tsv --kofam $T/vfa_calls_v15_routes.tsv --out $A/tables/vfa/vfa_calls_v15_final_r2.tsv --tabdir $T > $A/logs/c3_vfa_final.log
python3 $A/scripts/vfa_routes_outputs.py --calls $A/tables/vfa/vfa_calls_v15_final_r2.tsv --steps $T/vfa_routes_steps_long_sens-union.tsv.gz --old $A/tables/vfa/vfa_calls_per_genome_keyword.tsv --tableS6 "Manuscript/v14_tracked/Tables/Table S6.csv" --hyddb Annotation/combined/bugfix/hydrogenase_class_per_genome_HydDB.tsv --fba_grade Verification_Package_2026-11/14_gem_fba_gunc/fba_parsed/p3_model_grade.tsv --fba_dep Verification_Package_2026-11/14_gem_fba_gunc/fba_parsed/p3_gapfill_dependence.tsv --out_tables $A/tables/vfa_v15_final_r2 --out_figs $A/figures --fig_name FigS7_v15_final_r2 > $A/logs/c3_vfa_final_outputs.log
tail -1 $A/logs/c3_kofam_check.log; tail -1 $A/logs/c3_union_check.log; cat $A/logs/c3_vfa_final.log
