#!/usr/bin/env python3
"""Fig 6 D-E tables, route rule r2.
D: share of CEMG genomes with a complete acetate / propionate / butyrate route, all 366 CEMG representatives and the 134 HQ
   GUNC-pass subset, from the route calls (primary columns acetate/propionate/butyrate = route rule with steps filled by
   KOfam OR an accepted Bakta name; md5 checked against its DONE file).
E: the 134: route calls (marker-based) vs FBA-predicted capacity (gap-fill dependence grade evidence_strong or evidence_partial =
   >= 5% of the maximum production flux retained when gap-filled reactions are blocked).
Baselines: the earlier marker basis (gapseq AND DRAM module completeness >= 0.8, mpc_rumen_guilds_per_genome.tsv) reproduces
245/17/35 of 366 and 121/8/11 of 134; FBA 76/62/27 of 134. usage: p2_f3_fig6DE_tables_r2.py"""
import csv, os, hashlib
RC = os.path.expandvars(os.path.expandvars('${ANALYSIS_DIR}')); T = f"{RC}/Revision_2026-11-18/tables"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
VF = f"{RC}/Revision_2026-11-18_A2/tables/vfa/vfa_calls_v15_final_r2.tsv"; DONE = VF[:-4] + ".DONE"
D = f"{RC}/Manuscript/coauthor_revision_2026-08/data"; MPC = f"{RC}/Annotation/combined/mpc_rumen_guilds_per_genome.tsv"
LOG = open(f"{T}/F3_Fig6DE_SUMMARY_r2.txt", "w")
def say(*a):
    s = " ".join(map(str, a)); print(s); LOG.write(s + "\n")
dm = [l.split()[1] for l in open(DONE) if l.startswith("md5")][0]; assert md5(VF) == dm == "f29274045b194097cc939f7b95cc0450", "VFA table md5 != DONE"
for p in (VF, MPC, f"{D}/p3_model_grade.tsv", f"{D}/p3_gapfill_dependence.tsv"): say("input", os.path.relpath(p, RC), md5(p))
V = {r["genome_id"]: r for r in csv.DictReader(open(VF), delimiter="\t")}; assert len(V) == 412
grade = {r["genome_id"]: r for r in csv.DictReader(open(f"{D}/p3_model_grade.tsv"), delimiter="\t")}
Q134 = {g for g, r in grade.items() if r["grade"] == "quantitative" and r["origin"] == "CEMG"}; assert len(Q134) == 134
assert Q134 == {g for g, r in V.items() if r["HQ134"] == "True"}, "HQ134 column != p3_model_grade quantitative CEMG"
say("ASSERT HQ134 column == p3_model_grade quantitative CEMG (134): OK")
CEMG = {g for g, r in V.items() if r["origin"] == "CEMG"}; assert len(CEMG) == 366 and Q134 <= CEMG
P = ("acetate", "propionate", "butyrate")
# baseline: earlier marker basis
M = {r["genome_id"]: r for r in csv.DictReader(open(MPC), delimiter="\t")}
old = lambda g, p: float(M[g][f"{p}_DRAM"]) >= 0.8 and float(M[g][f"{p}_gapseq"]) >= 0.8
b366 = [sum(old(g, p) for g in CEMG) for p in P]; b134 = [sum(old(g, p) for g in Q134) for p in P]
say("BASELINE v14 marker basis: 366", b366, "134", b134); assert b366 == [245, 17, 35] and b134 == [121, 8, 11]
fba = {}
for r in csv.DictReader(open(f"{D}/p3_gapfill_dependence.tsv"), delimiter="\t"): fba[(r["genome_id"], r["product"])] = r["grade"]
fcap = lambda g, p: fba.get((g, p)) in ("evidence_strong", "evidence_partial")
f134 = [sum(fcap(g, p) for g in Q134) for p in P]; say("BASELINE FBA defensible of 134:", f134); assert f134 == [76, 62, 27]
new = lambda g, p: V[g][p] == "True"
n366 = [sum(new(g, p) for g in CEMG) for p in P]; n134 = [sum(new(g, p) for g in Q134) for p in P]
say("v15 route calls (primary): 366", n366, "134", n134)
assert n366 == [235, 35, 34] and n134 == [114, 17, 16], "counts != r2 DONE / expected"; say("ASSERT primary counts == r2 DONE file and expectation (CEMG 235/35/34 i.e. propionate 35/366 = 9.6%; HQ134 114/17/16): OK")
rp = sum(V[g]["propionate"] == "True" for g in V if V[g]["origin"] == "RF"); say("RF propionate (r2):", rp); assert rp == 0
k366 = [sum(V[g][p + "_kofam_only"] == "True" for g in CEMG) for p in P]; k134 = [sum(V[g][p + "_kofam_only"] == "True" for g in Q134) for p in P]
say("KOfam-only lower bound: 366", k366, "134", k134); assert k366 == [179, 19, 28] and k134 == [100, 10, 13]
rows = []
for i, p in enumerate(P):
    rows += [("D", p.capitalize(), "All CEMG MAGs (n = 366)", 366, n366[i]), ("D", p.capitalize(), "HQ, GUNC-filtered (n = 134)", 134, n134[i]),
             ("E", p.capitalize(), "Route-based", 134, n134[i]), ("E", p.capitalize(), "FBA-predicted", 134, f134[i])]
    say(f"  {p}: 366 {n366[i]} ({100*n366[i]/366:.1f}%; v14 {b366[i]}, {100*b366[i]/366:.1f}%); 134 {n134[i]} ({100*n134[i]/134:.1f}%; v14 {b134[i]}); FBA {f134[i]} ({100*f134[i]/134:.1f}%); FBA/marker {f134[i]/n134[i] if n134[i] else float('nan'):.2f}x")
with open(f"{T}/F3_Fig6DE_values_r2.tsv", "w") as o:
    o.write("panel\tvfa\tgroup\tn_genomes\tn_called\tpct\n")
    for r in rows: o.write("\t".join(map(str, r)) + f"\t{100*r[4]/r[3]:.4f}\n")
# overlap of marker and FBA on the 134
for p in P:
    a = {g for g in Q134 if new(g, p)}; b = {g for g in Q134 if fcap(g, p)}
    say(f"  overlap {p} (134): both {len(a & b)}, route only {len(a - b)}, FBA only {len(b - a)}")
# compare with the rule-c2 values table: only D propionate (366) may differ
prev = {(r["panel"], r["vfa"], r["group"]): int(r["n_called"]) for r in csv.DictReader(open(f"{T}/F3_Fig6DE_values.tsv"), delimiter="\t")}
cur = {(r[0], r[1], r[2]): r[4] for r in rows}; assert prev.keys() == cur.keys() and len(cur) == 12
diff = {k: (prev[k], cur[k]) for k in cur if prev[k] != cur[k]}; say("changed vs rule C2 table:", diff)
assert diff == {("D", "Propionate", "All CEMG MAGs (n = 366)"): (37, 35)}; say("ASSERT only D propionate 366 changed (37 -> 35); panel E unchanged: OK")
say("DONE_OK"); LOG.close()
