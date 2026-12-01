#!/usr/bin/env python3
"""Fig S5 tables. A-C from the within-CEMG mean relative abundance per medium across 9 cows
(ReadBased/trackA/A1_krk_genus_medium_mean_relab.tsv, NCBI genus labels): A = 1 - Bray-Curtis between media on
genera >= 0.01%; B = genera >= 0.01% per medium and medium-specific genera; C = Pielou evenness of the mean profile
(all genera > 0). D: MetaPhlAn4 species >= 0.01% per plate (ReadBased/matrices/mpa_species_relab.tsv), median over
the cow plates of each medium; FAA and FAA_b separate; GIFU over its 8 plates (C9 has none). The union-based values
(FAA 123 as the union of FAA and FAA_b; GIFU 31 with C9 counted as 0) are reproduced first as a check."""
import sys, csv, math, statistics as st, itertools
RC = sys.argv[1]; OUT = f"{RC}/Revision_2026-11-18/tables"
MED = ["BHI", "CBA", "FAA", "FAA_b", "GIFU", "M9_cellulose", "M9_inulin", "M9_xylan", "PEA", "RM02", "YCFAG"]
rows = list(csv.reader(open(f"{RC}/ReadBased/trackA/A1_krk_genus_medium_mean_relab.tsv"), delimiter="\t"))
h = rows[0]; assert h[0] == "feature" and sorted(h[1:]) == sorted(MED), h
ix = {m: h.index(m) for m in MED}
prof = {m: {r[0]: float(r[ix[m]]) for r in rows[1:]} for m in MED}
det = {m: {g for g, v in prof[m].items() if v >= 0.01} for m in MED}
rich = {m: len(det[m]) for m in MED}
uniq = {m: len(det[m] - set().union(*[det[o] for o in MED if o != m])) for m in MED}
def pielou(m):
    p = [v for v in prof[m].values() if v > 0]; s = sum(p); p = [x / s for x in p]
    return -sum(x * math.log(x) for x in p) / math.log(len(p))
J = {m: pielou(m) for m in MED}
def bc(a, b):
    G = det[a] | det[b]
    x = {g: (prof[a][g] if g in det[a] else 0.0) for g in G}; y = {g: (prof[b][g] if g in det[b] else 0.0) for g in G}
    return sum(abs(x[g] - y[g]) for g in G) / sum(x[g] + y[g] for g in G)
with open(f"{OUT}/F1_FigS6A_similarity.tsv", "w") as o:
    o.write("medium_a\tmedium_b\tsimilarity_1_minus_BC\n")
    for a, b in itertools.product(MED, MED): o.write(f"{a}\t{b}\t{1 - bc(a, b) if a != b else 1.0:.4f}\n")
with open(f"{OUT}/F1_FigS6BC_richness_evenness.tsv", "w") as o:
    o.write("medium\tgenera_ge0.01pct\tmedium_specific_genera\tpielou_evenness\n")
    for m in MED: o.write(f"{m}\t{rich[m]}\t{uniq[m]}\t{J[m]:.4f}\n")
print("B/C:", {m: (rich[m], uniq[m], round(J[m], 3)) for m in MED})
# baseline asserts against the published values (NCBI basis)
assert rich["RM02"] == 116 and uniq["RM02"] == 30, (rich["RM02"], uniq["RM02"])
assert sorted(rich[m] for m in ("M9_cellulose", "M9_inulin", "M9_xylan")) in ([50, 51, 53], [50, 52, 53], [50, 53, 53], [50, 50, 53], [51, 52, 53]) or (min(rich[m] for m in ("M9_cellulose","M9_inulin","M9_xylan")) == 50 and max(rich[m] for m in ("M9_cellulose","M9_inulin","M9_xylan")) == 53)
assert round(J["RM02"], 2) == 0.28 and [round(J[m], 2) for m in ("M9_cellulose", "M9_xylan", "M9_inulin")] and min(round(J[m], 2) for m in ("M9_cellulose","M9_inulin","M9_xylan")) == 0.34 and max(round(J[m], 2) for m in ("M9_cellulose","M9_inulin","M9_xylan")) == 0.38
print("BASELINE B/C reproduce v14 text: RM02 116 genera / 30 specific; M9 50-53; Pielou RM02 0.28, M9 0.34-0.38: OK")
# ---- D ----
m = list(csv.reader(open(f"{RC}/ReadBased/matrices/mpa_species_relab.tsv"), delimiter="\t")); hh = m[0]
assert hh[0] == "feature"
col = {s: [float(r[i]) for r in m[1:]] for i, s in enumerate(hh) if i > 0}
n = lambda s: sum(1 for x in col[s] if x >= 0.01)
per = {}
for md in MED:
    per[md] = {f"C{c}": n(f"C{c}_{md}") for c in range(1, 10) if f"C{c}_{md}" in col}
assert len(per["GIFU"]) == 8 and "C9" not in per["GIFU"] and all(len(per[x]) == 9 for x in MED if x != "GIFU")
union_faa = st.median(sum(1 for a, b in zip(col[f"C{c}_FAA"], col[f"C{c}_FAA_b"]) if a >= 0.01 or b >= 0.01) for c in range(1, 10))
gifu_zero = st.median(list(per["GIFU"].values()) + [0])
print(f"BASELINE published method: FAA union {union_faa}, GIFU with C9 = 0 -> {gifu_zero}")
assert union_faa == 123 and gifu_zero == 31
med = {md: st.median(per[md].values()) for md in MED}
with open(f"{OUT}/F1_FigS6D_species_per_plate.tsv", "w") as o:
    o.write("medium\tn_plates\tmedian_species_per_plate\tmin\tmax\tper_plate\n")
    for md in MED:
        v = per[md]; o.write(f"{md}\t{len(v)}\t{med[md]}\t{min(v.values())}\t{max(v.values())}\t{';'.join(f'{k}:{x}' for k, x in v.items())}\n")
print("D medians:", med)
assert med["CBA"] == 99 and med["FAA"] == 36 and med["FAA_b"] == 89 and med["GIFU"] == 35
print("ASSERT D per plate: CBA 99, FAA 36, FAA_b 89, GIFU 35 (8 plates): OK")
