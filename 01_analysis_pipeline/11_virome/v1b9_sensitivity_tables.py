#!/usr/bin/env python3
"""Assemble caller_sensitivity.tsv (rows = metric, columns = genomad, vs2, union) from
tables/V1b_{SET}_metrics.tsv (v1b7) and tables/V1b_per_arm_votus.tsv (arm, set, contigs, vOTUs; from the v1b/v1b3 logs),
and the supplementary-figure tables (V1b_FigSX_tags.tsv, V1b_FigSX_paired.tsv). Also states agreement of direction and
significance (alpha 0.05) across the three sets. usage: v1b9_sensitivity_tables.py TABLES"""
import csv, sys
T = sys.argv[1]; SETS = ["genomad", "vs2", "union"]
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
M = {}
for s in SETS:
    rows = rd(f"{T}/V1b_{s}_metrics.tsv"); assert [*rows[0].keys()] == ["metric", "value"]
    M[s] = {r["metric"]: r["value"] for r in rows}
keys = [k for k in M["genomad"]]
for s in SETS: assert [*M[s]] == keys, (s, "metric keys differ")
pa = rd(f"{T}/V1b_per_arm_votus.tsv"); assert {(r["arm"], r["set"]) for r in pa} == {(a, s) for a in ("CEMG", "RF") for s in SETS}, pa
PA = {(r["arm"], r["set"]): r for r in pa}
LOG = open(f"{T}/V1b_caller_sensitivity_SUMMARY.txt", "w")
def say(*a):
    x = " ".join(map(str, a)); print(x); LOG.write(x + "\n")
with open(f"{T}/caller_sensitivity.tsv", "w") as o:
    o.write("metric\t" + "\t".join(SETS) + "\n")
    for a in ("CEMG", "RF"):
        o.write(f"{a}_caller_contigs\t" + "\t".join(PA[(a, s)]["contigs"] for s in SETS) + "\n")
        o.write(f"{a}_arm_vOTUs\t" + "\t".join(PA[(a, s)]["vOTUs"] for s in SETS) + "\n")
    for k in keys: o.write(k + "\t" + "\t".join(str(M[s][k]) for s in SETS) + "\n")
# agreement
for test in ("Fig7B", "Fig7D", "cum3M"):
    d = []
    for s in SETS:
        c, r, p = float(M[s][f"{test}_median_CEMG"]), float(M[s][f"{test}_median_RF"]), float(M[s][f"{test}_exact_p"])
        n = M[s][f"{test}_CEMG_gt_RF_cows"]
        d.append(("CEMG>RF" if c > r else "RF>CEMG" if r > c else "tie", p < 0.05, f"{s}: median {M[s][f'{test}_median_CEMG']} vs {M[s][f'{test}_median_RF']}, CEMG>RF {n}, p {p:.4f}"))
    say(f"{test}: direction {'AGREES' if len({x[0] for x in d}) == 1 else 'DISAGREES'}; significance {'AGREES' if len({x[1] for x in d}) == 1 else 'DISAGREES'} | " + " | ".join(x[2] for x in d))
# figure tables
with open(f"{T}/V1b_FigSX_tags.tsv", "w") as o:
    o.write("set\tclass\tn_vOTUs\tpct\n")
    for s in SETS:
        for t in ("CEMG-only", "shared", "RF-only"): o.write(f"{s}\t{t}\t{M[s]['vOTUs_' + t]}\t{M[s]['pct_' + t]}\n")
with open(f"{T}/V1b_FigSX_paired.tsv", "w") as o:
    o.write("set\tpanel\tcow\tCEMG\tRF\n")
    for s in SETS:
        rows = rd(f"{T}/V1b_{s}_percow_richness.tsv"); assert [r["cow"] for r in rows] == [f"C{i}" for i in range(1, 10)]
        for r in rows:
            o.write(f"{s}\tB\t{r['cow']}\t{r['cemg_cumulative_full']}\t{r['rf_full']}\n")
            o.write(f"{s}\tD\t{r['cow']}\t{r['cemg_median_per_plate_3M']}\t{r['rf_3M']}\n")
with open(f"{T}/V1b_FigSX_stats.tsv", "w") as o:
    o.write("set\tpanel\tCEMG_gt_RF_cows\texact_p\n")
    for s in SETS:
        for pnl, k in (("B", "Fig7B"), ("D", "Fig7D")): o.write(f"{s}\t{pnl}\t{M[s][k + '_CEMG_gt_RF_cows']}\t{M[s][k + '_exact_p']}\n")
say("DONE_OK"); LOG.close()
