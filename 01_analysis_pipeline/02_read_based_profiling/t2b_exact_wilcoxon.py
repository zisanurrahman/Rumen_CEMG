#!/usr/bin/env python3
"""Exact two-sided Wilcoxon signed-rank P by full enumeration of the 2^n sign assignments (zero differences dropped,
mid-ranks for ties). scipy 1.x switches to a normal approximation when absolute differences tie, so the P values
are recomputed exactly here. Writes tables/T2_FigS3_wilcoxon_exact.tsv."""
import csv, itertools, sys, numpy as np
from scipy.stats import rankdata
RV = sys.argv[1]
def exact(c, r):
    d = np.array(c, float) - np.array(r, float); d = d[d != 0]; rk = rankdata(np.abs(d))
    obs = min(rk[d > 0].sum(), rk[d < 0].sum()); tot = rk.sum(); hit = 0; n = 0
    for s in itertools.product((0, 1), repeat=len(d)):
        w = rk[np.array(s, bool)].sum(); hit += min(w, tot - w) <= obs + 1e-9; n += 1
    return hit / n, len(set(np.abs(d))) < len(d)
v = list(csv.DictReader(open(f"{RV}/tables/T2_FigS3_values.tsv"), delimiter="\t"))
old = {(r["level"], r["labelling"], r["threshold"]): r for r in csv.DictReader(open(f"{RV}/tables/T2_FigS3_wilcoxon.tsv"), delimiter="\t")}
with open(f"{RV}/tables/T2_FigS3_wilcoxon_exact.tsv", "w") as o:
    o.write("level\tlabelling\tthreshold\tmedian_CEMG\tmedian_RF\tcows_CEMG_gt_RF\tp_wilcoxon_exact\tp_scipy_previous\tties_in_abs_diff\n")
    for k, r0 in old.items():
        sub = sorted([r for r in v if (r["level"], r["labelling"], r["threshold"]) == k], key=lambda r: r["cow"])
        assert len(sub) == 9
        p, ties = exact([int(r["CEMG_cumulative"]) for r in sub], [int(r["RF"]) for r in sub])
        o.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{r0['median_CEMG']}\t{r0['median_RF']}\t{r0['cows_CEMG_gt_RF']}\t{p:.4f}\t{r0['p_wilcoxon_exact']}\t{ties}\n")
print(open(f"{RV}/tables/T2_FigS3_wilcoxon_exact.tsv").read())
