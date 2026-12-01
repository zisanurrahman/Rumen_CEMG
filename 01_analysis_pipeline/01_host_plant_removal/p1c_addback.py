#!/usr/bin/env python3
"""Genera lost > 1% of reads to the plant filter (step 2), so the plant-removed pairs of C5-C9 are added back to
their RF genus counts and RF genus richness is recomputed with the same rule as t1_t4_compute.py (relative
abundance = count / sum of genus counts in the sample; CEMG = union of the cow's plates). CEMG and the other RF
libraries are unchanged. Published labelling: removed G-row clade counts; relabelled: removed counts from
p1b_relabel.py."""
import sys, gzip, csv, collections, statistics as st
import itertools, numpy as np
from scipy.stats import rankdata
def exactp(c, r):  # exact two-sided signed-rank P by full sign enumeration (as t2b_exact_wilcoxon.py)
    d = np.array(c, float) - np.array(r, float); d = d[d != 0]; rk = rankdata(np.abs(d))
    obs = min(rk[d > 0].sum(), rk[d < 0].sum()); tot = rk.sum()
    return sum(min(w, tot - w) <= obs + 1e-9 for w in (rk[np.array(s, bool)].sum() for s in itertools.product((0, 1), repeat=len(d)))) / 2 ** len(d)
RV = sys.argv[1]; RV15 = sys.argv[2]; COWS = [f"C{i}" for i in range(1, 10)]; ADD = ("C5", "C6", "C7", "C8", "C9"); KREP = {"C5": RV15, "C6": RV15, "C7": RV15, "C8": f"{RV}/tables", "C9": f"{RV}/tables"}; THR = (0.001, 0.01, 0.1)
cnt = {v: collections.defaultdict(collections.Counter) for v in ("published", "relabelled")}
typ = {}
with gzip.open(f"{RV}/tables/R1_public_labels_long.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["level"] != "genus": continue
        cnt[r["version"]][r["sample"]][r["name"]] += int(r["count"]); typ[r["sample"]] = (r["type"], r["cow"])
assert len(typ) == 107
rem = {v: collections.defaultdict(collections.Counter) for v in ("published", "relabelled")}
for cow in ADD:
    for ln in open(f"{KREP[cow]}/T10_P1_{cow}_plantremoved_public.kreport"):
        c = ln.rstrip("\n").split("\t")
        if c[3] == "G": rem["published"][cow][c[5].strip()] += int(c[1])
with open(f"{RV15}/P1_genus_relabelled_removed_vs_retained.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        rem["relabelled"][r["cow"]][r["genus"]] += int(r["removed_pairs"])
assert all(rem[v][c] for v in rem for c in ADD)
def det(counter, thr):
    t = sum(counter.values()) or 1
    return {k for k, v in counter.items() if 100 * v / t >= thr}
out = open(f"{RV15}/P1_step3_RF_richness_addback_5cows.tsv", "w")
out.write("labelling\tthreshold\tcow\tRF_published\tRF_addback\tCEMG_cumulative\tCEMG_only_pub\tCEMG_only_addback\tRF_only_pub\tRF_only_addback\n")
summ = []
for ver in ("published", "relabelled"):
    for thr in THR:
        rows = []
        for cow in COWS:
            C = set().union(*[det(cnt[ver][s], thr) for s, (t, cw) in typ.items() if t == "CEMG" and cw == cow])
            rf = [s for s, (t, cw) in typ.items() if t == "RF" and cw == cow]; assert len(rf) == 1
            R0 = det(cnt[ver][rf[0]], thr)
            R1 = det(cnt[ver][rf[0]] + rem[ver][cow], thr) if cow in ADD else R0
            rows.append((cow, len(R0), len(R1), len(C), len(C - R0), len(C - R1), len(R0 - C), len(R1 - C)))
            out.write(f"{ver}\t{thr}\t" + "\t".join(map(str, rows[-1])) + "\n")
        c = [r[3] for r in rows]
        for k, lab in ((1, "published"), (2, "addback")):
            r_ = [r[k] for r in rows]
            summ.append(f"{ver}\t{thr}\t{lab}\t{st.median(c)}\t{st.median(r_)}\t{sum(a > b for a, b in zip(c, r_))}\t{exactp(c, r_):.4f}\t"
                        f"{st.mean([r[4 if k == 1 else 5] for r in rows]):.1f} +/- {st.stdev([r[4 if k == 1 else 5] for r in rows]):.1f}\t"
                        f"{st.mean([r[6 if k == 1 else 7] for r in rows]):.1f} +/- {st.stdev([r[6 if k == 1 else 7] for r in rows]):.1f}")
out.close()
with open(f"{RV15}/P1_step3_summary_5cows.tsv", "w") as o:
    o.write("labelling\tthreshold\tRF_version\tmedian_CEMG\tmedian_RF\tcows_CEMG_gt_RF\tp_exact\tCEMG_only_mean_sd\tRF_only_mean_sd\n" + "\n".join(summ) + "\n")
print(open(f"{RV15}/P1_step3_summary_5cows.tsv").read())
# assert the unchanged RF rows reproduce the published values
t1 = [l for l in summ if l.startswith("relabelled\t0.1\tpublished")][0].split("\t")
assert t1[3] == "71" and t1[4] == "42" and t1[5] == "9", t1
print("ASSERT: unchanged-RF relabelled >= 0.1% reproduces T1 (71 vs 42, 9/9)")
