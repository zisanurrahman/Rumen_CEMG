#!/usr/bin/env python3
"""Fig 3 input tables. A-B: outputs of t6_fig3_analysis.py (relabelled = GTDB genera), copied with asserts.
C: recomputed from R1_merged_genus_long.tsv.gz merged DB, genus >= 0.01%
of genus-assigned reads, FAA_b averaged with FAA (ten media); totals = per-cow |panel genera| / |all-media genera|;
selected = per cow, of the 19 selected genera detected in RF, % detected on a panel medium. Mean +/- sample SD over 9 cows."""
import sys, statistics as st
from collections import defaultdict
import pandas as pd
RC = sys.argv[1]; T10 = f"{RC}/Revision_2026-10-21/tables"; OUT = f"{RC}/Revision_2026-11-18/tables"
A = pd.read_csv(f"{T10}/T6_Fig3A_values.tsv", sep="\t"); A = A[A.version == "relabelled"].copy()
B = pd.read_csv(f"{T10}/T6_Fig3B_values.tsv", sep="\t"); B = B[B.version == "relabelled"].copy()
assert len(A) == 6 and len(B) == 19
k3 = A[A.k == 3].iloc[0]; k4 = A[A.k == 4].iloc[0]
assert k3.insample_panel == "CBA+M9_inulin+RM02" and round(k3.insample, 1) == 78.4 and round(k3.loco_mean, 1) == 78.4 and round(k3.loco_sd, 1) == 6.2 and round(k4.loco_mean, 1) == 82.9, (k3, k4)
A.to_csv(f"{OUT}/F2_Fig3A_values.tsv", sep="\t", index=False); B.to_csv(f"{OUT}/F2_Fig3B_values.tsv", sep="\t", index=False)
long = pd.read_csv(f"{T10}/R1_merged_genus_long.tsv.gz", sep="\t")
d = long[long.version == "relabelled"].copy(); assert d["sample"].nunique() == 107
d["rel"] = d["count"] / d.groupby("sample")["count"].transform("sum") * 100
THR = 0.01; P2 = ("CBA", "M9_cellulose"); P3 = ("CBA", "M9_inulin", "RM02")
c = d[d.type == "CEMG"]; assert c["sample"].nunique() == 98
piv = c.pivot_table(index=["cow", "name"], columns="medium", values="rel", aggfunc="sum", fill_value=0.0)
piv["FAA"] = (piv["FAA"] + piv["FAA_b"]) / 2; piv = piv.drop(columns="FAA_b")
ms = defaultdict(dict)
for cow in sorted(c.cow.unique()):
    sub = piv.xs(cow, level="cow"); have = set(c[c.cow == cow].medium) - {"FAA_b"}
    for m in sub.columns:
        if m in have: ms[cow][m] = set(sub[m][sub[m] >= THR].index)
r = d[d.type == "RF"]; rf = {cow: set(s.name[s.rel >= THR]) for cow, s in r.groupby("cow")}
SEL = ['Fibrobacter','Ruminococcus','Butyrivibrio','Pseudobutyrivibrio','Ruminobacter','Prevotella','Roseburia','Lachnospira','Bacteroides','Streptococcus','Selenomonas','Bifidobacterium','Anaerovibrio','Pyramidobacter','Fusobacterium','Clostridium','Megasphaera','Succiniclasticum','Succinivibrio']
assert len(SEL) == 19 and len(ms) == 9
rows = []
for name, panel in (("Richness-optimal (CBA + M9-inulin + RM02)", P3), ("Rumen-optimal (CBA + M9-cellulose)", P2)):
    tot, sel = [], []
    for cow in sorted(ms):
        allg = set().union(*ms[cow].values()); u = set().union(*[ms[cow].get(m, set()) for m in panel])
        tot.append(100 * len(u) / len(allg))
        det = [g for g in SEL if g in rf[cow]]; sel.append(100 * sum(g in u for g in det) / len(det))
    rows.append((name, "Total genus richness (%)", st.mean(tot), st.stdev(tot), ";".join(f"{x:.2f}" for x in tot)))
    rows.append((name, "Selected rumen genera in RF (%)", st.mean(sel), st.stdev(sel), ";".join(f"{x:.2f}" for x in sel)))
C = pd.DataFrame(rows, columns=["panel", "measure", "mean", "sd", "per_cow"])
C.to_csv(f"{OUT}/F2_Fig3C_values.tsv", sep="\t", index=False)
print(C.to_string())
v = [round(x, 1) for x in C["mean"]]
assert v == [78.4, 86.7, 53.1, 88.3], v
t6 = pd.read_csv(f"{T10}/T6_Fig3C_values.tsv", sep="\t"); t6 = t6[t6.version == "relabelled"]
assert abs(t6.iloc[0].total_richness_pct - C["mean"][0]) < 0.01 and abs(t6.iloc[1].total_richness_pct - C["mean"][2]) < 0.01
print("ASSERT Fig 3: A k=3 78.4 in-sample, LOCO 78.4 +/- 6.2, k=4 LOCO 82.9; C totals 78.4 / 53.1 (= T6), selected 86.7 / 88.3: OK")
