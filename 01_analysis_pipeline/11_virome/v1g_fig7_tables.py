#!/usr/bin/env python3
"""Fig 7 value tables and the Fig 7C Pearson correlation.
Inputs (all in the tables directory unless noted):
  V1_percow_richness.tsv               (v1f_analyse.py; harmonised geNomad-only catalogue, both arms)
  V1_harmonised_membership.tsv         (copy of out/v1c_harmonised/harmonised_membership.tsv)
  V1_harmonised_mediumplus_bacphlip.tsv(copy of out/v1d_taxlife/harmonised_mediumplus_bacphlip.tsv)
  V1_Fig7E_host_links.tsv              (v1i_host_panelE.py; EXTENDED CEMG catalogue, geNomad + VirSorter2)
  T1_Fig2AB_values.tsv (t1_t4_compute.py; Fig 2A basis: public DB, GTDB genera, >= 0.1% of genus-assigned reads)
Outputs: V1_Fig7{A,BD,C,E,F}_values.tsv, V1_Fig7_stats.tsv. usage: v1g_fig7_tables.py <project dir>"""
import csv, sys, os, hashlib, statistics as st, collections
from scipy.stats import pearsonr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_wilcoxon import exact_wilcoxon
RC = sys.argv[1]; T = f"{RC}/Revision_2026-11-18/tables"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
COWS = [f"C{i}" for i in range(1, 10)]
stats = []
def S(panel, k, v): stats.append((panel, k, v)); print(panel, k, v)
# A
mem = rd(f"{T}/V1_harmonised_membership.tsv"); tc = collections.Counter(r["source_tag"] for r in mem); N = len(mem)
assert set(tc) <= {"CEMG-only", "RF-only", "shared"}
with open(f"{T}/V1_Fig7A_values.tsv", "w") as o:
    o.write("class\tn_vOTUs\tpct\n")
    for t in ("CEMG-only", "shared", "RF-only"): o.write(f"{t}\t{tc[t]}\t{100*tc[t]/N:.1f}\n")
S("A", "total_vOTUs", N)
# B, D
pc = {r["cow"]: r for r in rd(f"{T}/V1_percow_richness.tsv")}; assert sorted(pc) == COWS
B = [(c, int(pc[c]["cemg_cumulative_full"]), int(pc[c]["rf_full"]), float(pc[c]["cemg_median_per_plate_3M"]), int(pc[c]["rf_3M"])) for c in COWS]
with open(f"{T}/V1_Fig7BD_values.tsv", "w") as o:
    o.write("cow\tcemg_cumulative_full\trf_full\tcemg_median_per_plate_3M\trf_3M\n")
    for r in B: o.write("\t".join(map(str, r)) + "\n")
for pan, i, j in (("B", 1, 2), ("D", 3, 4)):
    a = [r[i] for r in B]; b = [r[j] for r in B]; w = exact_wilcoxon(a, b)
    S(pan, "median_CEMG", st.median(a)); S(pan, "median_RF", st.median(b)); S(pan, "CEMG_gt_RF_cows", sum(x > y for x, y in zip(a, b)))
    S(pan, "exact_two_sided_p", round(w["p"], 6)); S(pan, "n_nonzero_pairs", w["n"])
# C
f2 = rd(f"{RC}/Revision_2026-10-21/tables/T1_Fig2AB_values.tsv")
assert hashlib.md5(open(f"{RC}/Revision_2026-10-21/tables/T1_Fig2AB_values.tsv", "rb").read()).hexdigest() == "148c804f9dcd42843b0fe6a9f773dd91"
g = {r["cow"]: r for r in f2}; assert sorted(g) == COWS
C = [(c, int(pc[c]["cemg_cumulative_full"]), int(g[c]["CEMG_cumulative"]), int(pc[c]["rf_full"]), int(g[c]["RF"])) for c in COWS]
with open(f"{T}/V1_Fig7C_values.tsv", "w") as o:
    o.write("cow\tcemg_vOTU_cumulative\tcemg_genus_cumulative\trf_vOTU\trf_genus\n")
    for r in C: o.write("\t".join(map(str, r)) + "\n")
for lab, i, j in (("CEMG", 1, 2), ("RF", 3, 4)):
    r, p = pearsonr([x[i] for x in C], [x[j] for x in C]); S("C", f"pearson_r_{lab}", round(r, 4)); S("C", f"pearson_p_{lab}", round(p, 4))
# E
E = rd(f"{T}/V1_Fig7E_host_links.tsv")
assert sum(int(r["n_vOTUs"]) for r in E if r["evidence"] in ("CRISPR", "prophage")) == 413
import shutil; shutil.copyfile(f"{T}/V1_Fig7E_host_links.tsv", f"{T}/V1_Fig7E_values.tsv")
# F
bp = [r for r in rd(f"{T}/V1_harmonised_mediumplus_bacphlip.tsv") if r["status"] == "ok"]
tag = {r["votu_id"]: r["source_tag"] for r in mem}; assert all(r["seq_id"] in tag for r in bp)
with open(f"{T}/V1_Fig7F_values.tsv", "w") as o:
    o.write("arm\tn\tvirulent\ttemperate\tpct_virulent\tpct_temperate\n")
    for arm, sel in (("CEMG", {"CEMG-only", "shared"}), ("RF", {"RF-only", "shared"})):
        x = [r for r in bp if tag[r["seq_id"]] in sel]; v = sum(float(r["Virulent"]) >= 0.5 for r in x); n = len(x)
        o.write(f"{arm}\t{n}\t{v}\t{n-v}\t{100*v/n:.1f}\t{100*(n-v)/n:.1f}\n"); S("F", f"{arm}_n_virulent_temperate", f"{n} {v} {n-v}")
with open(f"{T}/V1_Fig7_stats.tsv", "w") as o:
    o.write("panel\tstatistic\tvalue\n")
    for r in stats: o.write("\t".join(map(str, r)) + "\n")
print("DONE_OK")
