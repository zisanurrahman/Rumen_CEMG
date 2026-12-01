#!/usr/bin/env python3
"""Fig S4 tables (and Table S2 as a control) from per-library Kraken2 genus counts.
Source: tables/K1_merged_long.tsv.gz (merged custom + PlusPFP database, version 'published' = genus named from
the NCBI taxonomy of the classified node). Relative abundance = % of genus-assigned reads per library; mean over the cows of each
medium; FAA = simple mean of the FAA and FAA-2 medium means (both 9 libraries).
Controls: (1) per-medium means == ReadBased/trackA/A1_krk_genus_medium_mean_relab.tsv (all genera x 11 media);
(2) Table S1 == the published Table S1 cell by cell (medium, rank, genus, value to 2 dp);
(3) Fig S5: 24 a priori genera in five guilds (as defined in build_v2_core.py), media ordered by the
summed share of the 24 genera; panel B = six rumen fermentative genera, Corynebacterium + Proteus, other;
media order and panel B values asserted against the published figure. Writes tables/F4_*.tsv and Table_S1_v15_rebuilt.csv."""
import ast, csv, gzip, os, re, collections, hashlib
RC = os.path.expandvars(os.path.expandvars('${ANALYSIS_DIR}')); T = f"{RC}/Revision_2026-11-18/tables"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
K1 = f"{T}/K1_merged_long.tsv.gz"; A1P = f"{RC}/ReadBased/trackA/A1_krk_genus_medium_mean_relab.tsv"
S1P = f"{RC}/Manuscript/v14_tracked/Tables/Table S1.csv"; BV = f"{RC}/Manuscript_ReadBased_Draft/figures/build_v2_core.py"
LOG = open(f"{T}/F4_SUMMARY.txt", "w")
def say(*a):
    s = " ".join(map(str, a)); print(s); LOG.write(s + "\n")
for p in (K1, A1P, S1P, BV): say("input", os.path.relpath(p, RC), md5(p))
cnt = collections.defaultdict(lambda: collections.defaultdict(int)); smed = {}
with gzip.open(K1, "rt") as f:
    rd = csv.DictReader(f, delimiter="\t"); assert rd.fieldnames == ["sample", "type", "cow", "medium", "version", "level", "name", "count"]
    for r in rd:
        if r["type"] == "CEMG" and r["version"] == "published" and r["level"] == "genus":
            cnt[r["sample"]][r["name"]] += int(r["count"]); smed[r["sample"]] = r["medium"]
assert len(cnt) == 98, len(cnt)
rel = {s: {g: 100 * n / sum(d.values()) for g, d in [(None, None)] for g, n in []} for s in []}
rel = {}
for s, d in cnt.items():
    tot = sum(d.values()); rel[s] = {g: 100 * n / tot for g, n in d.items()}
bym = collections.defaultdict(list)
for s, m in smed.items(): bym[m].append(s)
say("libraries per medium:", {m: len(v) for m, v in sorted(bym.items())})
genera = sorted({g for d in rel.values() for g in d})
mean = {m: {g: sum(rel[s].get(g, 0) for s in ss) / len(ss) for g in genera} for m, ss in bym.items()}
# control 1: A1
A1 = {r["feature"]: r for r in csv.DictReader(open(A1P), delimiter="\t")}
MED11 = ["BHI", "CBA", "FAA", "FAA_b", "GIFU", "M9_cellulose", "M9_inulin", "M9_xylan", "PEA", "RM02", "YCFAG"]
bad = 0; checked = 0
for g in set(A1) | set(genera):
    for m in MED11:
        a = float(A1[g][m]) if g in A1 else 0.0; b = mean[m].get(g, 0.0); checked += 1
        bad += abs(round(b, 5) - a) > 1.5e-5
say(f"CONTROL 1 per-medium means vs A1 table: {checked} cells, {bad} differ (tolerance: A1 rounding to 5 dp)"); assert bad == 0
# FAA = simple mean of FAA and FAA-2
MED10 = ["BHI", "CBA", "FAA", "GIFU", "M9_cellulose", "M9_inulin", "M9_xylan", "PEA", "RM02", "YCFAG"]
M = {m: dict(mean[m]) for m in MED10}
M["FAA"] = {g: (mean["FAA"][g] + mean["FAA_b"][g]) / 2 for g in genera}
# Table S2 (control)
rows = list(csv.reader(open(S1P, encoding="utf-8-sig")))
title, hdr, body = rows[0][0], rows[1], [r for r in rows[2:] if any(r)]
assert hdr == ["medium", "rank", "genus", "mean_rel_abundance (%)"], hdr
order = list(dict.fromkeys(r[0] for r in body)); assert sorted(order) == sorted(MED10)
# the published values are Python round(x, 2) of the A1 means as stored (5 dp floats). Two cells distinguish this from rounding the
# full-precision mean or decimal half-up: M9_inulin Limosilactobacillus 3.095 -> 3.1 (binary 3.09500..02) and Prevotella 2.605 -> 2.6 (binary 2.60499..98)
r2 = lambda v: f"{round(float(f'{v:.5f}'), 2):g}"
new = []
for m in order:
    top = sorted(genera, key=lambda g: (-M[m][g], g))[:15]
    for i, g in enumerate(top, 1): new.append([m, str(i), g, r2(M[m][g])])
diff = [(a, b) for a, b in zip(body, new) if [a[0], a[1], a[2]] != b[:3] or abs(float(a[3]) - float(b[3])) > 1e-9]
say(f"CONTROL 2 Table S1 vs v14: {len(body)} rows x 4 cells, {len(diff)} rows differ"); assert len(body) == 150 and len(new) == 150 and not diff, diff[:5]
with open(f"{T}/Table_S1_v15_rebuilt.csv", "w", newline="", encoding="utf-8") as o:
    w = csv.writer(o); w.writerow([title, "", "", ""]); w.writerow(hdr); w.writerows(new)
# weighting check (build_v2_core used 8/17 and 9/17)
wfaa = {g: (8 * mean["FAA"][g] + 9 * mean["FAA_b"][g]) / 17 for g in genera}
say(f"note: build_v2_core.py weights FAA 8/17 + FAA-2 9/17 (assumes 8 FAA libraries; the Kraken data have {len(bym['FAA'])}); Table S1 and the v14 Fig S5 use the simple mean "
    f"(e.g. FAA Selenomonas simple {M['FAA']['Selenomonas']:.2f} vs weighted {wfaa['Selenomonas']:.2f}; Corynebacterium + Proteus {M['FAA']['Corynebacterium'] + M['FAA']['Proteus']:.2f} vs {wfaa['Corynebacterium'] + wfaa['Proteus']:.2f}; v14 figure prints 14 and 23)")
# Fig S4 guilds parsed from build_v2_core.py
src = open(BV).read(); guilds = ast.literal_eval(re.search(r"guilds=(\{.*?\n\})", src, re.S).group(1))
G24 = [(gl, g) for gl, gs in guilds.items() for g in gs]; assert len(G24) == 24 and len({g for _, g in G24}) == 24
miss = [g for _, g in G24 if g not in genera]; say("Fig S5 genera absent from the data:", miss or "none")
rum = {m: sum(M[m].get(g, 0) for _, g in G24) for m in MED10}
ORDER = sorted(MED10, key=lambda m: -rum[m])
V14ORD = ["M9_cellulose", "M9_xylan", "M9_inulin", "CBA", "PEA", "FAA", "BHI", "YCFAG", "GIFU", "RM02"]
say("CONTROL 3a media order (summed share of the 24 genera, descending):", ORDER, "== v14:", ORDER == V14ORD); assert ORDER == V14ORD
SIX = ["Roseburia", "Pseudobutyrivibrio", "Selenomonas", "Bifidobacterium", "Sharpea", "Lachnospira"]
PB = {m: (sum(M[m].get(g, 0) for g in SIX), M[m].get("Corynebacterium", 0) + M[m].get("Proteus", 0)) for m in ORDER}
V14B = {"M9_cellulose": (80, 0), "M9_xylan": (78, 0), "M9_inulin": (71, 0), "CBA": (25, None), "PEA": (21, 19), "FAA": (16, 23), "BHI": (15, 46), "YCFAG": (7, 61), "GIFU": (None, 67), "RM02": (None, 70)}
for m, (a, b) in V14B.items():
    if a is not None: assert round(PB[m][0]) == a, (m, PB[m])
    if b is not None and b > 0: assert round(PB[m][1]) == b, (m, PB[m])
say("CONTROL 3b panel B printed values == v14 figure (17 labels): OK")
V14A = {("Roseburia", "M9_cellulose"): "28", ("Selenomonas", "CBA"): "22", ("Bacteroides", "PEA"): "16", ("Pseudobutyrivibrio", "M9_inulin"): "23",
        ("Bacteroides", "RM02"): "2.0", ("Prevotella", "M9_xylan"): "2.0", ("Lachnospira", "M9_inulin"): "2", ("Selenomonas", "FAA"): "14", ("Veillonella", "FAA"): "0.7"}
lab = lambda v: (f"{v:.0f}" if v >= 2 else f"{v:.1f}") if v >= 0.5 else ""
for (g, m), s in V14A.items(): assert lab(M[m][g]) == s, (g, m, M[m][g], s)
say(f"CONTROL 3c panel A spot cells == v14 figure ({len(V14A)} cells): OK")
with open(f"{T}/F4_FigS5A_heatmap.tsv", "w") as o:
    o.write("guild\tgenus\tmedium\tmedium_order\tmean_rel_abundance_pct\tlabel\n")
    for gl, g in G24:
        for i, m in enumerate(ORDER, 1): o.write(f"{gl}\t{g}\t{m}\t{i}\t{M[m].get(g, 0):.6g}\t{lab(M[m].get(g, 0))}\n")
with open(f"{T}/F4_FigS5B_composition.tsv", "w") as o:
    o.write("medium\tmedium_order\tsix_rumen_fermentative_pct\tcorynebacterium_proteus_pct\tother_pct\n")
    for i, m in enumerate(ORDER, 1): o.write(f"{m}\t{i}\t{PB[m][0]:.6g}\t{PB[m][1]:.6g}\t{100 - PB[m][0] - PB[m][1]:.6g}\n")
say("DONE_OK"); LOG.close()
