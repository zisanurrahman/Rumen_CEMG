#!/usr/bin/env python3
"""Numbers on the harmonised (geNomad-only, both arms) catalogue. Reads by header name, asserts joins."""
import csv, os, sys, statistics as st, collections, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_wilcoxon import exact_wilcoxon
B = os.path.expandvars("${PROJECT_DIR}"); R = f"{B}/revision_2026-11-18"; O = f"{R}/out"; T = f"{R}/tables"
COWS = [f"C{i}" for i in range(1, 10)]
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
mem = rd(f"{O}/v1c_harmonised/harmonised_membership.tsv"); tag = {r["votu_id"]: r["source_tag"] for r in mem}
N = len(mem); tc = collections.Counter(tag.values())
out = open(f"{T}/V1_harmonised_SUMMARY.txt", "w")
def say(*a):
    s = " ".join(map(str, a)); print(s); out.write(s + "\n")
say(f"harmonised vOTUs {N}: " + ", ".join(f"{k} {v} ({100*v/N:.1f}%)" for k, v in tc.items()))
q = rd(f"{O}/v1c_harmonised/checkv_quality_summary_reps.tsv"); assert {r["contig_id"] for r in q} == set(tag), "CheckV reps != membership"
ql = {r["contig_id"]: r["checkv_quality"] for r in q}
qc = collections.Counter(ql.values()); mp = qc["Complete"] + qc["High-quality"] + qc["Medium-quality"]
say(f"CheckV: complete {qc['Complete']}, high {qc['High-quality']}, medium {qc['Medium-quality']}, >=medium {mp} ({100*mp/N:.2f}%); by tag:",
    {t: sum(1 for v, x in tag.items() if x == t and ql[v] in ('Complete', 'High-quality', 'Medium-quality')) for t in tc})
tx = rd(f"{O}/v1d_taxlife/harmonised_votu_taxonomy.tsv"); assert {r["seq_name"] for r in tx} <= set(tag)
lin = {r["seq_name"]: r["lineage"] for r in tx}
cls = [v for v in tag if [x for x in lin.get(v, "").split(";") if x and x != "Viruses"]]
cau = [v for v in cls if "Caudoviricetes" in lin[v]]
say(f"taxonomy: classified {len(cls)} ({100*len(cls)/N:.1f}%), Caudoviricetes {len(cau)} = {100*len(cau)/len(cls):.1f}% of classified")
meta = {r["sample"] if "sample" in r else None: r for r in []}
sheet = [l.rstrip("\n").split("\t") for l in open(f"{B}/metadata/read_based_samples.tsv") if l.split("\t")[0] in ("CEMG", "RF")]
assert len(sheet) == 107
def load(path):
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t")
        ci = [i for i, c in enumerate(h) if c.endswith("Covered Fraction")]; ni = [i for i, c in enumerate(h) if c.endswith("Read Count")]
        assert len(ci) == 1 and len(ni) == 1, (path, h)
        det, hit = set(), set(); n = 0
        for l in f:
            x = l.rstrip("\n").split("\t"); n += 1
            if float(x[ci[0]]) >= 0.75: det.add(x[0])
            if float(x[ni[0]]) >= 1: hit.add(x[0])
    assert n == N, (path, n, N)
    return det, hit
full, sub, atd = {}, {}, {}
for typ, sid, *_ in sheet:
    full[sid] = (typ, load(f"{O}/v1e_map/full/{sid}.tsv"))
    sub[sid] = load(f"{O}/v1e_map/sub3M/{sid}.tsv")[0]
    si = open(f"{O}/v1e_map/sub3M/{sid}.subinfo").read().split("\t"); assert si[0] == sid
    atd[sid] = si[3].strip() == "1"
excluded = [s for s, a in atd.items() if not a]; say("below 3 M pairs (excluded from equal depth):", excluded)
assert excluded == ["C5_FAA"], excluded
cow = lambda sid: sid.split("_")[0]
rows = []; cumC, rfF, medC, rfS, cumCs, rRO_C, rRO_R = [], [], [], [], [], [], []
ro = {v for v, t in tag.items() if t == "RF-only"}
for c in COWS:
    cem = [s for s, (t, _) in full.items() if t == "CEMG" and cow(s) == c]; rf = [s for s, (t, _) in full.items() if t == "RF" and cow(s) == c]; assert len(rf) == 1
    cum = set().union(*[full[s][1][0] for s in cem]); r_ = full[rf[0]][1][0]
    cems = [s for s in cem if atd[s]]
    per = [len(sub[s]) for s in cems]; cs = set().union(*[sub[s] for s in cems]); rs = sub[rf[0]]
    rows.append((c, len(cem), len(cum), len(r_), len(cems), st.median(per), st.mean(per), len(cs), len(rs), len(cs & ro), len(rs & ro)))
    cumC.append(len(cum)); rfF.append(len(r_)); medC.append(st.median(per)); rfS.append(len(rs)); cumCs.append(len(cs)); rRO_C.append(len(cs & ro)); rRO_R.append(len(rs & ro))
with open(f"{T}/V1_percow_richness.tsv", "w") as o:
    o.write("cow\tn_cemg_plates\tcemg_cumulative_full\trf_full\tn_cemg_plates_3M\tcemg_median_per_plate_3M\tcemg_mean_per_plate_3M\tcemg_cumulative_3M\trf_3M\tcemg_cum_3M_RFonly_vOTUs\trf_3M_RFonly_vOTUs\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
def test(lab, a, b):
    w = exact_wilcoxon(a, b)
    say(f"{lab}: median {st.median(a)} vs {st.median(b)}; CEMG>RF {sum(x > y for x, y in zip(a, b))}/9; exact two-sided p = {w['p']:.4f} (n={w['n']})")
test("Fig 7B cumulative per-cow (full depth, covfrac>=0.75)", cumC, rfF)
test("Fig 7D per-library at 3 M (CEMG per-cow true median per plate vs RF)", medC, rfS)
test("3 M cumulative CEMG vs RF", cumCs, rfS)
test("audit-A restricted check: RF-only vOTUs only (3 M)", rRO_C, rRO_R)
# recruitment of CEMG-only vOTUs to RF (full depth)
co = [r for r in mem if r["source_tag"] == "CEMG-only"]
rfs = {cow(s): s for s, (t, _) in full.items() if t == "RF"}
own1 = own75 = any1 = any75 = multi = 0
with open(f"{T}/V1_cemgonly_rf_recruitment.tsv", "w") as o:
    o.write("votu_id\tcemg_cows\town_rf_ge1read\town_rf_detected\tany_rf_ge1read\tany_rf_detected\n")
    for r in co:
        cs = r["cemg_cows"].split(","); multi += len(cs) > 1
        o1 = any(r["votu_id"] in full[rfs[c]][1][1] for c in cs); o7 = any(r["votu_id"] in full[rfs[c]][1][0] for c in cs)
        a1 = any(r["votu_id"] in full[s][1][1] for s in rfs.values()); a7 = any(r["votu_id"] in full[s][1][0] for s in rfs.values())
        own1 += o1; own75 += o7; any1 += a1; any75 += a7
        o.write(f"{r['votu_id']}\t{r['cemg_cows']}\t{int(o1)}\t{int(o7)}\t{int(a1)}\t{int(a7)}\n")
n = len(co)
say(f"CEMG-only vOTUs {n} (multi-cow {multi}): own-cow RF >=1 read {own1} ({100*own1/n:.1f}%), own-cow RF detected {own75} ({100*own75/n:.1f}%), any RF >=1 read {any1} ({100*any1/n:.1f}%), any RF detected {any75} ({100*any75/n:.1f}%)")
# lifestyle
bp = rd(f"{O}/v1d_taxlife/harmonised_mediumplus_bacphlip.tsv")
ok = [r for r in bp if r["status"] == "ok"]; say(f"BACPHLIP: {len(bp)} >=medium, scored {len(ok)}, failed {len(bp)-len(ok)}")
for lab, sel in (("CEMG-only", {"CEMG-only"}), ("shared", {"shared"}), ("RF-only", {"RF-only"}), ("CEMG arm (CEMG-only+shared)", {"CEMG-only", "shared"}), ("RF arm (RF-only+shared)", {"RF-only", "shared"})):
    x = [r for r in ok if tag[r["seq_id"]] in sel]; v = sum(float(r["Virulent"]) >= 0.5 for r in x)
    say(f"  lifestyle {lab}: n {len(x)}, virulent {v} ({100*v/len(x) if x else 0:.1f}%), temperate {len(x)-v}")
out.close(); print("DONE_OK")
