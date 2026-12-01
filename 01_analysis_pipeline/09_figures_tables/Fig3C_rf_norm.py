"""Fig 3C: per cow, % of the genera detected in RF (all RF genera, and the 19 selected rumen genera present in RF)
recovered by the three-medium panel, the two-medium panel and all ten media (GTDB genera, >= 0.01% of genus-assigned
reads, FAA-2 averaged with FAA). usage: Fig3C_rf_norm.py R1_merged_genus_long.tsv.gz Fig3C_values.tsv"""
import sys, statistics as st
from collections import defaultdict
import pandas as pd
long = pd.read_csv(sys.argv[1], sep="\t"); out = sys.argv[2]
d = long[long.version == "relabelled"].copy(); assert d["sample"].nunique() == 107
d["rel"] = d["count"] / d.groupby("sample")["count"].transform("sum") * 100
THR = 0.01
c = d[d.type == "CEMG"]
piv = c.pivot_table(index=["cow","name"], columns="medium", values="rel", aggfunc="sum", fill_value=0.0)
piv["FAA"] = (piv["FAA"] + piv["FAA_b"]) / 2; piv = piv.drop(columns="FAA_b")
ms = defaultdict(dict)
for cow in sorted(c.cow.unique()):
    sub = piv.xs(cow, level="cow"); have = set(c[c.cow == cow].medium) - {"FAA_b"}
    for m in sub.columns:
        if m in have: ms[cow][m] = set(sub[m][sub[m] >= THR].index)
r = d[d.type == "RF"]; rf = {cow: set(s.name[s.rel >= THR]) for cow, s in r.groupby("cow")}
SEL = ['Fibrobacter','Ruminococcus','Butyrivibrio','Pseudobutyrivibrio','Ruminobacter','Prevotella','Roseburia','Lachnospira','Bacteroides','Streptococcus','Selenomonas','Bifidobacterium','Anaerovibrio','Pyramidobacter','Fusobacterium','Clostridium','Megasphaera','Succiniclasticum','Succinivibrio']
PANELS = [("CBA + M9-inulin + RM02 (3 media)", ("CBA","M9_inulin","RM02")),
          ("CBA + M9-cellulose (2 media)", ("CBA","M9_cellulose")),
          ("All 10 media", None)]
rows = []
for name, P in PANELS:
    for meas, ref in (("All genera in RF", lambda cow: rf[cow]), ("Selected rumen genera in RF", lambda cow: {g for g in SEL if g in rf[cow]})):
        v, nref, nrec = [], [], []
        for cow in sorted(ms):
            u = set().union(*(ms[cow].values() if P is None else [ms[cow].get(m, set()) for m in P]))
            R = ref(cow); k = len(R & u)
            v.append(100*k/len(R)); nref.append(len(R)); nrec.append(k)
        rows.append((name, meas, st.mean(v), st.stdev(v), ";".join(f"{x:.2f}" for x in v), ";".join(map(str,nrec)), ";".join(map(str,nref))))
C = pd.DataFrame(rows, columns=["panel","measure","mean","sd","per_cow_pct","per_cow_recovered","per_cow_in_RF"])
C.to_csv(out, sep="\t", index=False)
pd.set_option("display.width", 250); print(C[["panel","measure","mean","sd","per_cow_recovered","per_cow_in_RF"]].round(1).to_string())
