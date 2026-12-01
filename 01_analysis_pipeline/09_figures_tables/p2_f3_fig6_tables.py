#!/usr/bin/env python3
"""Tables for Fig 6 A-C (D-E in p2_f3_fig6DE_tables_r2.py).
A: hydrogenase classes per GTDB genus among CEMG genomes: every GTDB genus with >= 4 hydrogenase-carrying CEMG genomes
   (Table S5 classes [FeFe], Ech, [NiFe] group-1; genomes without a GTDB genus excluded; suffixes kept), asserted against
   the 17-genus list used for Fig 6A. The earlier rule (top 11 by carrier count among a hand list of 20 rumen genera,
   Figure6_genome_resolved_function.py) is reproduced first as a check.
B-C: make_figS12.py logic (md5-checked inputs), all 11 media incl. the second FAA culture (FAA_b, labelled FAA-2).
   Adds the Fisher odds ratio so the asterisk carries a direction (* enriched, dagger depleted; BH q < 0.05).
   The make_figS12 rows, n and asterisks are reproduced first as a check.
usage: p2_f3_fig6_tables.py"""
import csv, re, math, hashlib, collections, os
import numpy as np
from scipy.stats import fisher_exact
RC = os.path.expandvars(os.path.expandvars('${ANALYSIS_DIR}')); T = f"{RC}/Revision_2026-11-18/tables"
D = f"{RC}/Manuscript/coauthor_revision_2026-08/data"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
INP = {f"{D}/mag_cazy_family_counts.tsv": "16f1460a6706622ec80a82bd57de289e", f"{D}/mag_by_medium_detection.tsv": "e69d63e3ea0dcc1a1f805ce0055108e1",
       f"{D}/mag_fibre_guilds.tsv": "3cfc45d9306ff3fbb59f29fb7f7d54db"}
for p, m in INP.items(): assert md5(p) == m, p
LOG = open(f"{T}/F3_Fig6ABC_SUMMARY.txt", "w")
def say(*a):
    s = " ".join(map(str, a)); print(s); LOG.write(s + "\n")
for p in INP: say("input", os.path.relpath(p, RC), md5(p))
# ---------------- A ----------------
S6P = f"{RC}/Manuscript/v14_tracked/Tables/Table S6.csv"; say("input", os.path.relpath(S6P, RC), md5(S6P))
rows = list(csv.reader(open(S6P)))[1:]; h = rows[0]; S6 = [dict(zip(h, r)) for r in rows[1:]]
assert len(S6) == 412 and sum(r["origin"] == "CEMG" for r in S6) == 366
HYP = f"{RC}/Annotation/combined/bugfix/hydrogenase_class_per_genome_HydDB.tsv"; say("input", os.path.relpath(HYP, RC), md5(HYP))
HY = {r["genome_id"]: r for r in csv.DictReader(open(HYP), delimiter="\t")}; assert set(HY) == {r["genome_id"] for r in S6}
CL = [("FeFe", "[FeFe] H2ase", "FeFe"), ("Ech", "Ech H2ase", "NiFe_grp4_Ech"), ("NiFe1", "[NiFe] group-1 uptake H2ase", "NiFe_grp1_uptake")]
for r in S6:   # Table S5 and HydDB agree on presence of every class
    for _, s6c, hc in CL: assert (int(r[s6c]) > 0) == (int(HY[r["genome_id"]][hc]) > 0), (r["genome_id"], s6c)
say("ASSERT Table S6 hydrogenase classes == HydDB per-genome table (412 x 3): OK")
def genus(t):
    m = re.search(r"g__([^;]*)", t); return m.group(1) if m and m.group(1) else ""
cemg = [r for r in S6 if r["origin"] == "CEMG"]
for r in cemg:
    r["g"] = genus(r["gtdb_taxonomy"]); r["cls"] = {k: int(r[c]) > 0 for k, c, _ in CL}
    r["grp2"] = int(HY[r["genome_id"]]["NiFe_grp2"]) > 0; r["carrier"] = any(r["cls"].values())
nocar_grp2 = [r["genome_id"] for r in cemg if r["grp2"] and not r["carrier"]]
say(f"CEMG genomes with [NiFe] group-2 (not a Table S6 column): {sum(r['grp2'] for r in cemg)}; of these without any Table S6 class: {len(nocar_grp2)} {nocar_grp2}")
say(f"CEMG hydrogenase carriers (Table S6 classes): {sum(r['carrier'] for r in cemg)} of 366; without GTDB genus: {sum(r['carrier'] and not r['g'] for r in cemg)}")
# baseline: earlier rule
RUMEN = {'Butyrivibrio','Pseudobutyrivibrio','Selenomonas_A','Selenomonas','Schwartzia','Veillonella','Desulfovibrio','Denitrobacterium','Pyramidobacter',
         'Petrimonas','Lachnocurva','Anaerovibrio','Megasphaera','Succiniclasticum','Mitsuokella','Dialister','Prevotella','Bacteroides','Fibrobacter','Ruminococcus'}
def tab(genera):
    out = []
    for g in genera:
        gs = [r for r in cemg if r["g"] == g]
        out.append((g, sum(r["carrier"] for r in gs), sum(r["cls"]["FeFe"] for r in gs), sum(r["cls"]["Ech"] for r in gs), sum(r["cls"]["NiFe1"] for r in gs),
                    sum(r["grp2"] for r in gs), len(gs)))
    return out
cnt = collections.Counter(r["g"] for r in cemg if r["carrier"] and r["g"])
# earlier rule: pandas value_counts().head(11) on the hand list (ties kept in first-seen order; check the 11th place is not a tie)
vc = collections.Counter(r["g"] for r in cemg if r["carrier"] and r["g"] in RUMEN)
top = sorted(vc.items(), key=lambda x: -x[1]); assert top[10][1] > (top[11][1] if len(top) > 11 else 0) or len({g for g, n in top if n == top[10][1]}) <= 11 - sum(n > top[10][1] for _, n in top), top
top11 = [g for g, _ in top[:11]]
base = tab(top11)
# reference values of the earlier Fig 6A (genus: FeFe, Ech, NiFe group-1)
IMG = {"Butyrivibrio": (6, 9, 0), "Pyramidobacter": (6, 2, 0), "Bacteroides": (5, 0, 0), "Denitrobacterium": (0, 5, 4), "Schwartzia": (1, 3, 5),
       "Veillonella": (5, 0, 3), "Desulfovibrio": (1, 4, 4), "Selenomonas_A": (3, 3, 4), "Anaerovibrio": (2, 2, 0), "Lachnocurva": (2, 2, 0), "Petrimonas": (2, 0, 0)}
assert {b[0] for b in base} == set(IMG), sorted(b[0] for b in base)
for g, n, fe, ech, ni, _, _ in base: assert (fe, ech, ni) == IMG[g], (g, (fe, ech, ni), IMG[g])
say("BASELINE v12 rule (hand list of 20, top 11) reproduces the v14 Fig 6A bars exactly (11 genera x 3 classes): OK")
with open(f"{T}/F3_Fig6A_baseline_v12rule.tsv", "w") as o:
    o.write("genus\tcarriers\tFeFe\tEch_NiFe_grp4\tNiFe_grp1\tNiFe_grp2\tCEMG_genomes\n")
    for b in base: o.write("\t".join(map(str, b)) + "\n")
# new rule
new = sorted([g for g, n in cnt.items() if n >= 4], key=lambda g: (-cnt[g], g))
EXP = {"Butyrivibrio": 11, "Corynebacterium": 6, "Peptostreptococcus": 6, "Pyramidobacter": 6, "Olsenella_J": 6, "Bacteroides": 5, "Veillonella": 5,
       "Denitrobacterium": 5, "NK4A144": 5, "Schwartzia": 5, "Selenomonas_A": 4, "Porphyromonas": 4, "XBD2001": 4, "Peptoniphilus_A": 4, "Anaerococcus": 4,
       "Neofamilia": 4, "Desulfovibrio": 4}
assert {g: cnt[g] for g in new} == EXP, {g: cnt[g] for g in new}
say(f"ASSERT new rule (>= 4 carriers, GTDB genus): 17 genera as in Addendum 1: OK")
# would [NiFe] group-2 change the list?
cnt2 = collections.Counter(r["g"] for r in cemg if (r["carrier"] or r["grp2"]) and r["g"])
say("with group-2 counted as a carrier class, genera >= 4 unchanged:", sorted(g for g, n in cnt2.items() if n >= 4) == sorted(new))
say(f"dropped from v14 panel (fewer than 4 carriers): {[g for g in top11 if cnt[g] < 4]}; added: {[g for g in new if g not in top11]}")
with open(f"{T}/F3_Fig6A_values.tsv", "w") as o:
    o.write("genus\tcarriers\tFeFe\tEch_NiFe_grp4\tNiFe_grp1\tNiFe_grp2\tCEMG_genomes\n")
    for b in tab(new): o.write("\t".join(map(str, b)) + "\n")
with open(f"{T}/F3_hydrogenase_by_genus_all_CEMG.tsv", "w") as o:
    o.write("genus\tcarriers\tFeFe\tEch_NiFe_grp4\tNiFe_grp1\tNiFe_grp2\tCEMG_genomes\n")
    for b in sorted(tab(sorted(cnt)), key=lambda x: (-x[1], x[0])): o.write("\t".join(map(str, b)) + "\n")
for g in ("Butyrivibrio", "Veillonella"):
    b = tab([g])[0]; say(f"  {g}: carriers {b[1]}, [FeFe] {b[2]}, Ech {b[3]}, [NiFe] group-1 {b[4]}, group-2 {b[5]}")
# ---------------- B-C (make_figS12 logic) ----------------
M9 = ['M9_cellulose', 'M9_xylan', 'M9_inulin']; RICH = ['FAA_b', 'CBA', 'PEA', 'YCFAG', 'BHI', 'FAA', 'RM02', 'GIFU']; MEDIA = M9 + RICH
det = collections.defaultdict(lambda: collections.defaultdict(int)); allg = set()
for r in csv.DictReader(open(f"{D}/mag_by_medium_detection.tsv"), delimiter='\t'):
    if r['medium'] not in MEDIA: continue
    allg.add(r['genome_id'])
    if r['detected'] in ('1', 'True', 'TRUE', 'true'): det[r['genome_id']][r['medium']] += 1
allg = sorted(allg); N = len(allg); assert N == 412
dd = lambda g, m: det[g][m] >= 2
anyM9 = lambda g: any(dd(g, m) for m in M9)
Km = {m: sum(1 for g in allg if dd(g, m)) for m in MEDIA}
def enrich(mem, m):
    k = sum(1 for g in mem if dd(g, m)); return math.log2(((k + 0.5) / (len(mem) + 1)) / ((Km[m] + 0.5) / (N + 1)))
say("medium baseline detection %:", {m: round(100 * Km[m] / N, 1) for m in MEDIA})
gfam = {}; gphy = {}
for r in csv.DictReader(open(f"{RC}/Manuscript/v12/source_data/RumenCEMG_412reps_master.tsv"), delimiter='\t'):
    t = r['gtdb_taxonomy']; fm = re.search(r'f__([^;]*)', t); pm = re.search(r'p__([^;]*)', t)
    gfam[r['genome_id']] = fm.group(1) if fm and fm.group(1) else 'unclassified'; gphy[r['genome_id']] = pm.group(1) if pm and pm.group(1) else 'unclassified'
GUILDS = [('cellulose', ['GH5', 'GH8', 'GH9']), ('hemicellulose', ['GH10', 'GH26', 'GH43', 'GH51', 'GH53', 'GH67', 'GH115', 'GH120']),
          ('pectin', ['GH28', 'PL1', 'PL9', 'PL11', 'CE8', 'CE12']), ('starch', ['GH13', 'GH15', 'GH31', 'GH57', 'GH77', 'GH97'])]
carr = collections.defaultdict(set)
for r in csv.DictReader(open(f"{D}/mag_cazy_family_counts.tsv"), delimiter='\t'):
    for _, fams in GUILDS:
        for f in fams:
            if f in r and r.get(f, '0') not in ('0', '', None): carr[f].add(r['genome_id'])
def bh(p):
    idx = np.argsort(p); q = np.empty(len(p)); m = len(p); prev = 1
    for rank, i in enumerate(idx[::-1]): prev = min(prev, p[i] * m / (m - rank)); q[i] = prev
    return q
fr = []
for gname, fams in GUILDS:
    for f in fams:
        if len(carr.get(f, set())) >= 20:
            cs = carr[f]; nc = [g for g in allg if g not in cs]
            a = sum(anyM9(g) for g in cs); b = len(cs) - a; c = sum(anyM9(g) for g in nc); d = len(nc) - c
            OR, p = fisher_exact([[a, b], [c, d]])
            fr.append(dict(family=f, guild=gname, n=len(cs), m9_det_carriers=a, m9_det_noncarriers=c, pct_m9_carriers=round(100 * a / len(cs), 1),
                           pct_m9_noncarriers=round(100 * c / len(nc), 1), odds_ratio=OR, fisher_p=p, **{m: enrich(cs, m) for m in MEDIA}))
q = bh([r["fisher_p"] for r in fr])
for r, qq in zip(fr, q):
    r["bh_q"] = qq; r["direction"] = "enriched" if r["odds_ratio"] > 1 else "depleted"
    r["mark_v14"] = "*" if qq < 0.05 else ""
    r["mark_v15"] = ("*" if r["odds_ratio"] > 1 else "†") if qq < 0.05 else ""
V14B = {"GH5": (96, "*"), "GH8": (40, ""), "GH9": (44, "*"), "GH10": (43, "*"), "GH26": (45, "*"), "GH43": (118, "*"), "GH51": (80, "*"), "GH53": (52, "*"),
        "GH67": (21, ""), "GH115": (33, "*"), "GH120": (21, "*"), "GH28": (65, "*"), "PL1": (32, ""), "PL9": (34, "*"), "PL11": (33, "*"), "CE8": (56, "*"),
        "CE12": (45, "*"), "GH13": (302, "*"), "GH15": (26, "*"), "GH31": (120, "*"), "GH57": (53, "*"), "GH77": (206, "*"), "GH97": (60, "")}
assert [r["family"] for r in fr] == list(V14B), [r["family"] for r in fr]
for r in fr: assert (r["n"], r["mark_v14"]) == V14B[r["family"]], (r["family"], r["n"], r["mark_v14"])
say("BASELINE make_figS12 logic reproduces v14 Fig 6B rows, n and asterisks (23 families): OK")
for r in fr:
    if r["mark_v14"]: say(f"  {r['family']}: {r['direction']} OR {r['odds_ratio']:.2f}, detected on any M9 {r['pct_m9_carriers']}% of carriers vs {r['pct_m9_noncarriers']}% of non-carriers, q {r['bh_q']:.2g}, v15 mark {r['mark_v15']}")
say("depleted and significant:", [r["family"] for r in fr if r["mark_v15"] == "†"])
def famrows(guilds):
    out = []
    for gname, fams in guilds:
        for f in fams:
            if len(carr.get(f, set())) >= 20:
                cs = carr[f]; nc = [g for g in allg if g not in cs]
                a = sum(anyM9(g) for g in cs); b = len(cs) - a; c = sum(anyM9(g) for g in nc); d = len(nc) - c
                OR, p = fisher_exact([[a, b], [c, d]])
                out.append(dict(family=f, guild=gname, n=len(cs), m9_det_carriers=a, m9_det_noncarriers=c, pct_m9_carriers=round(100 * a / len(cs), 1),
                                pct_m9_noncarriers=round(100 * c / len(nc), 1), odds_ratio=OR, fisher_p=p, **{m: enrich(cs, m) for m in MEDIA}))
    for r, qq in zip(out, bh([r["fisher_p"] for r in out])):
        r["bh_q"] = qq; r["direction"] = "enriched" if r["odds_ratio"] > 1 else "depleted"
        r["mark"] = ("*" if r["odds_ratio"] > 1 else "\u2020") if qq < 0.05 else ""
    return out
def writeB(path, rows_):
    cols = ["family", "guild", "n", "m9_det_carriers", "m9_det_noncarriers", "pct_m9_carriers", "pct_m9_noncarriers", "odds_ratio", "fisher_p", "bh_q", "direction", "mark"] + MEDIA
    with open(path, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows_: o.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
for r in fr: r["mark"] = r["mark_v15"]
writeB(f"{T}/F3_Fig6B_families_v14basis.tsv", fr)
# rows: Table S8 definition 2 (DRAM guild families, build_cazy_guilds.py GUILDS, parsed from the file), >= 20 carriers
import ast
BG = f"{RC}/Audit_v14_2026-11/A_claims/work/hpc/coauthor_rev_2026-08/scripts/build_cazy_guilds.py"; assert md5(BG) == "18dd0c28840faed42cf2fdb9ce3aef1f"
dram = ast.literal_eval(re.search(r"GUILDS = (\{.*?\n\})", open(BG).read(), re.S).group(1))
ORDER_IN = {"cellulolytic": ['GH5', 'GH6', 'GH8', 'GH9', 'GH44', 'GH45', 'GH48'], "hemicellulolytic": ['GH10', 'GH11', 'GH26', 'GH43', 'GH51', 'GH53', 'GH54', 'GH67', 'GH115', 'GH120'],
            "pectinolytic": ['GH28', 'PL1', 'PL9', 'PL10', 'PL11', 'PL12', 'CE8'], "amylolytic": ['GH13', 'GH15', 'GH31', 'GH57', 'GH77', 'GH97']}
for k in dram: assert set(dram[k]) == set(ORDER_IN[k]), k   # display order = Table S8 order, membership from the script
need = {f for fs in dram.values() for f in fs} - set(carr)
for r in csv.DictReader(open(f"{D}/mag_cazy_family_counts.tsv"), delimiter='\t'):
    for f in need:
        if f in r and r.get(f, '0') not in ('0', '', None): carr[f].add(r['genome_id'])
say("definition 2 families absent from mag_cazy_family_counts.tsv (0 carriers):", sorted(f for f in need if f not in open(f"{D}/mag_cazy_family_counts.tsv").readline().split()))
G15 = [(n, ORDER_IN[k]) for n, k in (("cellulose", "cellulolytic"), ("hemicellulose", "hemicellulolytic"), ("pectin", "pectinolytic"), ("starch", "amylolytic"))]
for n, fams in G15: say(f"definition 2 {n}: carriers " + ", ".join(f"{f} {len(carr.get(f, set()))}" for f in fams))
fr15 = famrows(G15)
say("v15 panel B rows (definition 2, >= 20 carriers):", [r["family"] + r["mark"] for r in fr15])
old = {r["family"]: r for r in fr}
say("rows dropped vs v14:", sorted(set(old) - {r["family"] for r in fr15}), "; added:", sorted({r["family"] for r in fr15} - set(old)))
chg = [(r["family"], old[r["family"]]["mark_v15"], r["mark"], f"{old[r['family']]['bh_q']:.3g}->{r['bh_q']:.3g}") for r in fr15 if r["family"] in old and old[r["family"]]["mark_v15"] != r["mark"]]
say("marks changed by the new BH family set:", chg or "none")
writeB(f"{T}/F3_Fig6B_families.tsv", fr15)
gset = set()
for r in csv.DictReader(open(f"{D}/mag_fibre_guilds.tsv"), delimiter='\t'):
    if any(r[x] in ('1', 'True', 'TRUE', 'true') for x in ('is_cellulolytic', 'is_hemicellulolytic', 'is_pectinolytic', 'is_amylolytic')): gset.add(r['genome_id'])
tf = collections.defaultdict(list)
for g in gset: tf[gfam[g]].append(g)
tax = [(f, gs) for f, gs in tf.items() if f != 'unclassified' and len(gs) >= 10]
mM9 = lambda gs: np.mean([enrich(gs, m) for m in M9])
tax.sort(key=lambda x: -mM9(x[1]))
# layout: rows grouped by phylum (phyla ordered by their highest family), then by mean M9 enrichment within phylum
phy_of = lambda gs: gphy[gs[0]]
phy_rank = {}
for f, gs in tax: phy_rank.setdefault(phy_of(gs), len(phy_rank))
tax.sort(key=lambda x: (phy_rank[phy_of(x[1])], -mM9(x[1])))
V14C = [("Lactobacillaceae", 25), ("Lachnospiraceae", 45), ("Selenomonadaceae", 14), ("Streptococcaceae", 10), ("Peptoniphilaceae", 18), ("Bacteroidaceae", 38),
        ("Atopobiaceae", 18), ("Actinomycetaceae", 11), ("Mycobacteriaceae", 12)]
got = [(f, len(gs)) for f, gs in tax]
say("taxa (phylum-grouped):", got)
assert sorted(got) == sorted(V14C), got
assert got == V14C, got
say("BASELINE make_figS12 logic reproduces the v14 Fig 6C families, n and row order (grouped by phylum, then mean M9 enrichment; 9 rows): OK")
with open(f"{T}/F3_Fig6C_taxa.tsv", "w") as o:
    o.write("family\tphylum\tn\tmean_M9_enrichment\t" + "\t".join(MEDIA) + "\n")
    for f, gs in tax:
        ph = {gphy[g] for g in gs}; assert len(ph) == 1, (f, ph)
        o.write(f"{f}\t{ph.pop()}\t{len(gs)}\t{np.mean([enrich(gs, m) for m in M9]):.6g}\t" + "\t".join(f"{enrich(gs, m):.6g}" for m in MEDIA) + "\n")
say("DONE_OK"); LOG.close()
