#!/usr/bin/env python3
"""Fig 3 media-panel analysis: merged DB (kraken2_custom + PlusPFP), relative abundance = count / sum of genus counts in the
sample, genus present at >= 0.01%, FAA_b averaged with FAA (mean relative abundance of the two plates, then threshold;
10 media), all genera kept. SDs are sample SDs (n - 1).

Run for two labellings of the same reads:
  published  = NCBI genus ancestor of each taxid (reproduces compiled_genus_matrix.tsv)
  relabelled = custom genome nodes take their GTDB genus (suffix stripped), other taxids their NCBI genus
Fig 3A: exhaustive search over all k-media combinations (k = 1..6) maximising mean per-cow recovery; in-sample = best on
  9 cows; LOCO = best on 8 cows, scored on the held-out cow. Recovery = |union of panel genera| / |union of all media|.
Fig 3B: add media = per-cow greedy accumulation averaged over cows; add cows = genera of the 3-medium panel unioned over
  cows, exact mean over all cow subsets of each size (9 points).
Fig 3C: per panel, (i) total genus richness captured = mean per-cow in-sample recovery, (ii) % of RF rumen-associated
  genera recovered = per cow, RF genera (>= 0.01% in RF, same rule) that are rumen-associated, and the share of them
  present in that cow's panel media; mean over cows. Rumen-associated = GTDB genera (suffix stripped) of the 10,879
  genomes in kraken2_public_rumen (t6_rumen_genera.py). Also ten-media recovery of all RF genera and the abundance of
  RF genera not recovered by any medium.
args: RV_folder rumen_genera_tsv"""
import itertools, json, sys
from collections import defaultdict
import numpy as np, pandas as pd

RV, RG = sys.argv[1], sys.argv[2]
TB = f"{RV}/tables"
THR = 0.01
PANEL3 = ("CBA", "M9_inulin", "RM02")
PANEL2 = ("CBA", "M9_cellulose")
long = pd.read_csv(f"{TB}/R1_merged_genus_long.tsv.gz", sep="\t")
rumen = set(pd.read_csv(RG, sep="\t").gtdb_genus)
assert len(rumen) > 500, len(rumen)
LOG = open(f"{TB}/T6_fig3_SUMMARY.txt", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def rel_table(version):
    d = long[long.version == version].copy()
    assert d["sample"].nunique() == 107 and (d["count"] > 0).all()
    d["rel"] = d["count"] / d.groupby("sample")["count"].transform("sum") * 100
    return d


def cemg_sets(d):
    c = d[d.type == "CEMG"]
    assert c["sample"].nunique() == 98
    piv = c.pivot_table(index=["cow", "name"], columns="medium", values="rel", aggfunc="sum", fill_value=0.0)
    piv["FAA"] = (piv["FAA"] + piv["FAA_b"]) / 2
    piv = piv.drop(columns="FAA_b")
    ms = defaultdict(dict)
    for cow in sorted(c.cow.unique()):
        sub = piv.xs(cow, level="cow")
        have = set(c[c.cow == cow].medium) - {"FAA_b"}
        for m in sub.columns:
            if m in have:
                v = sub[m]; ms[cow][m] = set(v[v >= THR].index)
    return ms


def rf_table(d):
    r = d[(d.type == "RF") & (d.rel >= THR)]
    assert r["sample"].nunique() == 9
    return {cow: dict(zip(s.name, s.rel)) for cow, s in r.groupby("cow")}


def run(ms):
    COWS = sorted(ms)
    assert COWS == [f"C{i}" for i in range(1, 10)]
    assert all(len(ms[c]) == 10 for c in COWS[:8]) and len(ms["C9"]) == 9 and "GIFU" not in ms["C9"]
    media = sorted(set().union(*[set(ms[c]) for c in COWS]))
    assert len(media) == 10
    total = {c: len(set().union(*ms[c].values())) for c in COWS}
    rec = lambda c, p: 100 * len(set().union(*[ms[c].get(m, set()) for m in p])) / total[c]
    A = []
    for k in range(1, 7):
        combos = list(itertools.combinations(media, k))
        R = np.array([[rec(c, p) for c in COWS] for p in combos])
        mean_all = R.mean(1); b = int(np.argmax(mean_all))
        assert (mean_all == mean_all[b]).sum() == 1, f"tie in-sample k={k}"
        held, folds = [], []
        for i, c in enumerate(COWS):
            tr = np.delete(R, i, axis=1).mean(1); bb = int(np.argmax(tr))
            assert (tr == tr[bb]).sum() == 1, f"tie LOCO k={k} fold {c}"
            held.append(R[bb, i]); folds.append("+".join(combos[bb]))
        A.append(dict(k=k, insample=round(float(mean_all[b]), 2), insample_panel="+".join(combos[b]),
                      insample_sd_cows=round(float(R[b].std(ddof=1)), 2),
                      loco_mean=round(float(np.mean(held)), 2), loco_sd=round(float(np.std(held, ddof=1)), 2),
                      fold_panels=";".join(f"{c}:{f}" for c, f in zip(COWS, folds)),
                      n_distinct_fold_panels=len(set(folds)), loco_per_cow=";".join(f"{x:.1f}" for x in held)))
    curves = []
    for c in COWS:
        chosen, cur = [], []
        mc = [m for m in media if m in ms[c]]
        while len(chosen) < len(mc):
            nxt = max([m for m in mc if m not in chosen], key=lambda m: (rec(c, chosen + [m]), m))
            chosen.append(nxt); cur.append(rec(c, chosen))
        curves.append(cur + [100.0] * (len(media) - len(cur)))
    pg = {c: set().union(*[ms[c].get(m, set()) for m in PANEL3]) for c in COWS}
    T = len(set().union(*pg.values()))
    cows_curve = [100 * np.mean([len(set().union(*[pg[c] for c in s])) for s in itertools.combinations(COWS, n)]) / T
                  for n in range(1, 10)]
    B = dict(add_media=[round(float(x), 2) for x in np.mean(curves, 0)], add_cows=[round(float(x), 2) for x in cows_curve])
    return A, B, rec, COWS, media


out = {}
for version in ("published", "relabelled"):
    d = rel_table(version)
    ms = cemg_sets(d)
    A, B, rec, COWS, media = run(ms)
    say(f"== {version}")
    rf = rf_table(d)
    C, unrec, perc = [], [], []
    for pname, panel in (("richness-optimal CBA+M9_inulin+RM02", PANEL3), ("rumen-optimal CBA+M9_cellulose", PANEL2),
                         ("all ten media", tuple(media))):
        tot = [rec(c, panel) for c in COWS]
        allrf, rum, rpool_num, rpool_den = [], [], set(), set()
        for c in COWS:
            u = set().union(*[ms[c].get(m, set()) for m in panel])
            R_all = set(rf[c]); R_rum = R_all & rumen
            allrf.append(100 * len(R_all & u) / len(R_all))
            rum.append(100 * len(R_rum & u) / len(R_rum) if R_rum else np.nan)
            perc.append(dict(version=version, panel=pname, cow=c, total_richness_pct=round(rec(c, panel), 2),
                             n_RF_genera=len(R_all), n_RF_recovered=len(R_all & u), n_RF_rumen=len(R_rum),
                             n_RF_rumen_recovered=len(R_rum & u)))
        allp = set().union(*[set(rf[c]) for c in COWS])
        rec_any = {g for c in COWS for g in rf[c] if g in set().union(*[ms[c].get(m, set()) for m in panel])}
        C.append(dict(version=version, panel=pname, total_richness_pct=round(float(np.mean(tot)), 2),
                      total_richness_sd=round(float(np.std(tot, ddof=1)), 2),
                      RF_rumen_recovered_pct=round(float(np.nanmean(rum)), 2), RF_rumen_recovered_sd=round(float(np.nanstd(rum, ddof=1)), 2),
                      RF_all_recovered_pct=round(float(np.mean(allrf)), 2), RF_all_recovered_sd=round(float(np.std(allrf, ddof=1)), 2),
                      RF_all_recovered_pooled_pct=round(100 * len(rec_any) / len(allp), 2), n_RF_genera_pooled=len(allp),
                      mean_n_RF_rumen=round(float(np.mean([len(set(rf[c]) & rumen) for c in COWS])), 1)))
    # is CBA + M9_cellulose still the best k-medium panel for RF rumen-associated genera? (exhaustive, k = 1..3)
    for k in (1, 2, 3):
        sc = []
        for p in itertools.combinations(media, k):
            v = [100 * len(set(rf[c]) & rumen & set().union(*[ms[c].get(m, set()) for m in p])) / len(set(rf[c]) & rumen) for c in COWS]
            sc.append((round(float(np.mean(v)), 2), "+".join(p)))
        sc.sort(reverse=True)
        say(f"  rumen-optimal search k={k}: best {sc[0]}, 2nd {sc[1]}; CBA+M9_cellulose rank "
            f"{[s[1] for s in sc].index('CBA+M9_cellulose') + 1 if k == 2 else '-'}")
    # RF genera not recovered by any of the ten media in that cow
    for c in COWS:
        u = set().union(*ms[c].values())
        for g, a in rf[c].items():
            unrec.append(dict(version=version, cow=c, genus=g, RF_rel_pct=a, recovered=g in u, rumen_associated=g in rumen))
    U = pd.DataFrame(unrec)
    q = lambda s: dict(n=int(len(s)), median=round(float(s.median()), 4), q25=round(float(s.quantile(.25)), 4),
                       q75=round(float(s.quantile(.75)), 4), max=round(float(s.max()), 3),
                       pct_below_0_1=round(100 * float((s < 0.1).mean()), 1))
    low = dict(unrecovered=q(U[~U.recovered].RF_rel_pct), recovered=q(U[U.recovered].RF_rel_pct),
               unrecovered_share_of_RF_genus_reads_mean_pct=round(float(U[~U.recovered].groupby("cow").RF_rel_pct.sum().reindex(COWS, fill_value=0).mean()), 2))
    top = (U[~U.recovered].groupby("genus").agg(mean_RF_rel_pct_where_unrecovered=("RF_rel_pct", "mean"),
                                                max_RF_rel_pct=("RF_rel_pct", "max"), n_cows_unrecovered=("cow", "nunique"),
                                                rumen_associated=("rumen_associated", "first"))
           .sort_values("mean_RF_rel_pct_where_unrecovered", ascending=False).head(10).reset_index())
    top.insert(0, "version", version)
    out[version] = dict(A=A, B=B, C=C, perc=perc, low=low, top=top, U=U)
    for a in A:
        say(f"  k={a['k']} in-sample {a['insample']} ({a['insample_panel']}); LOCO {a['loco_mean']} +/- {a['loco_sd']}; "
            f"{a['n_distinct_fold_panels']} distinct fold panels")
    say("  3B add media", B["add_media"]); say("  3B add cows", B["add_cows"])
    for r in C:
        say(f"  3C {r['panel']}: total {r['total_richness_pct']}; RF rumen {r['RF_rumen_recovered_pct']}; RF all {r['RF_all_recovered_pct']} "
            f"(pooled {r['RF_all_recovered_pooled_pct']} of {r['n_RF_genera_pooled']})")
    say("  low-abundance check", json.dumps(low))
    say(top.to_string(index=False))

# the published-labelling run must reproduce the reference values
g = json.load(open(f"{TB}/T6_rebuild_gate_variants_full.json"))["genus_sum|novirus=False|thr=0.01|FAA_b=merge_mean"]
for a in out["published"]["A"]:
    k = str(a["k"])
    assert abs(a["insample"] - g["insample"][k][0]) < 0.01 and a["insample_panel"].split("+") == g["insample"][k][1]
    assert abs(a["loco_mean"] - g["loco"][k][0]) < 0.01 and abs(a["loco_sd"] - g["loco"][k][1]) < 0.01
assert all(abs(x - y) < 0.06 for x, y in zip(out["published"]["B"]["add_media"], g["B_media_greedy"]))
assert all(abs(x - y) < 0.06 for x, y in zip(out["published"]["B"]["add_cows"], g["B_cows_mean"]))
say("ASSERT published-labelling run equals the accepted gate variant (3A and 3B): OK")

pd.DataFrame([dict(version=v, **a) for v in out for a in out[v]["A"]]).to_csv(f"{TB}/T6_Fig3A_values.tsv", sep="\t", index=False)
pd.DataFrame([dict(version=v, curve=cv, x=i + 1, value=x) for v in out for cv in ("add_media", "add_cows")
              for i, x in enumerate(out[v]["B"][cv])]).to_csv(f"{TB}/T6_Fig3B_values.tsv", sep="\t", index=False)
pd.DataFrame([r for v in out for r in out[v]["C"]]).to_csv(f"{TB}/T6_Fig3C_values.tsv", sep="\t", index=False)
pd.DataFrame([r for v in out for r in out[v]["perc"]]).to_csv(f"{TB}/T6_Fig3C_per_cow.tsv", sep="\t", index=False)
pd.concat([out[v]["U"] for v in out]).to_csv(f"{TB}/T6_RF_genera_recovery_by_ten_media.tsv", sep="\t", index=False)
pd.concat([out[v]["top"] for v in out]).to_csv(f"{TB}/T6_RF_unrecovered_top10.tsv", sep="\t", index=False)
json.dump({v: out[v]["low"] for v in out}, open(f"{TB}/T6_RF_unrecovered_abundance.json", "w"), indent=1)
say("DONE_OK")
