#!/usr/bin/env python3
""">= medium (CheckV complete/high/medium) vOTUs by recovery tag and per cow, for one caller set
(genomad = primary; vs2; union). Same inputs and loaders as v1b7_analyse_set.py.
- split CEMG-only / shared / RF-only and rate per vOTU; Fisher exact CEMG-only vs RF-only rate (context)
- per cow: cumulative >= medium vOTU richness (full depth, covered fraction >= 0.75) CEMG (all plates) vs RF; exact two-sided
  Wilcoxon (full enumeration), direction count; same at 3 M pairs (CEMG per-plate median, and cumulative over plates)
- CheckV completeness by arm (CEMG arm = CEMG-only + shared, RF arm = RF-only + shared) and by tag: n with an estimate,
  median, IQR (Python statistics.quantiles, method exclusive), share >= 50%
Baseline (genomad): 325 >= medium = 249 CEMG-only / 8 shared / 68 RF-only. usage: p2_v1c_mediumplus.py SET"""
import csv, os, sys, statistics as st, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_wilcoxon import exact_wilcoxon
from scipy.stats import fisher_exact
B = os.path.expandvars("${PROJECT_DIR}"); R = f"{B}/revision_2026-11-18"; O = f"{R}/out"; T = f"{R}/tables"
COWS = [f"C{i}" for i in range(1, 10)]; SET = sys.argv[1]
if SET == "genomad": DM, DMAP = f"{O}/v1c_harmonised", f"{O}/v1e_map"
elif SET in ("vs2", "union"): DM, DMAP = f"{O}/v1c_{SET}", f"{O}/v1b6_map_{SET}"
else: raise SystemExit("bad set")
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
mem = rd(f"{DM}/harmonised_membership.tsv"); tag = {r["votu_id"]: r["source_tag"] for r in mem}; N = len(mem)
q = rd(f"{DM}/checkv_quality_summary_reps.tsv"); assert {r["contig_id"] for r in q} == set(tag)
Q = {r["contig_id"]: r for r in q}
MP = {v for v, r in Q.items() if r["checkv_quality"] in ("Complete", "High-quality", "Medium-quality")}
out = open(f"{T}/V1c_{SET}_SUMMARY.txt", "w"); MET = []
def say(*a):
    s = " ".join(map(str, a)); print(s); out.write(s + "\n")
def met(k, v): MET.append((k, v))
TAGS = ("CEMG-only", "shared", "RF-only")
tc = collections.Counter(tag.values()); mc = collections.Counter(tag[v] for v in MP)
say(f"[{SET}] vOTUs {N}; >= medium {len(MP)}: " + ", ".join(f"{t} {mc[t]} of {tc[t]} ({100*mc[t]/tc[t]:.2f}%)" for t in TAGS))
for t in TAGS: met(f"ge_medium_{t}", mc[t]); met(f"vOTUs_{t}", tc[t]); met(f"rate_pct_{t}", round(100 * mc[t] / tc[t], 2))
met("ge_medium_total", len(MP)); met("CEMGonly_share_of_ge_medium_pct", round(100 * mc["CEMG-only"] / len(MP), 1)); met("CEMGonly_share_of_vOTUs_pct", round(100 * tc["CEMG-only"] / N, 1))
OR, p = fisher_exact([[mc["CEMG-only"], tc["CEMG-only"] - mc["CEMG-only"]], [mc["RF-only"], tc["RF-only"] - mc["RF-only"]]])
met("rate_ratio_CEMGonly_over_RFonly", round((mc["CEMG-only"] / tc["CEMG-only"]) / (mc["RF-only"] / tc["RF-only"]), 2)); met("fisher_OR", round(OR, 2)); met("fisher_p", f"{p:.3g}")
say(f"  rate CEMG-only / RF-only = {(mc['CEMG-only']/tc['CEMG-only'])/(mc['RF-only']/tc['RF-only']):.2f}x; Fisher OR {OR:.2f}, p {p:.3g}")
if SET == "genomad": assert len(MP) == 325 and (mc["CEMG-only"], mc["shared"], mc["RF-only"]) == (249, 8, 68); say("BASELINE V1 split 249 / 8 / 68: OK")
# per cow
sheet = [l.rstrip("\n").split("\t") for l in open(f"{B}/metadata/read_based_samples.tsv") if l.split("\t")[0] in ("CEMG", "RF")]; assert len(sheet) == 107
def det(path):
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t"); ci = [i for i, c in enumerate(h) if c.endswith("Covered Fraction")]; assert len(ci) == 1
        s = set(); n = 0
        for l in f:
            x = l.rstrip("\n").split("\t"); n += 1
            if float(x[ci[0]]) >= 0.75: s.add(x[0])
    assert n == N; return s
full = {sid: (typ, det(f"{DMAP}/full/{sid}.tsv")) for typ, sid, *_ in sheet}
sub = {sid: det(f"{DMAP}/sub3M/{sid}.tsv") for typ, sid, *_ in sheet}
atd = {}
for typ, sid, *_ in sheet:
    si = open(f"{DMAP}/sub3M/{sid}.subinfo").read().split("\t"); assert si[0] == sid; atd[sid] = si[3].strip() == "1"
assert [s for s, a in atd.items() if not a] == ["C5_FAA"]
cow = lambda s: s.split("_")[0]
a_all, b_all, a_cum, b_cum, a_med, b_sub, a_c3 = [], [], [], [], [], [], []
rows = []
for c in COWS:
    cem = [s for s, (t, _) in full.items() if t == "CEMG" and cow(s) == c]; rf = [s for s, (t, _) in full.items() if t == "RF" and cow(s) == c]; assert len(rf) == 1
    cumall = set().union(*[full[s][1] for s in cem]); rfall = full[rf[0]][1]
    cm, rm = len(cumall & MP), len(rfall & MP)
    cems = [s for s in cem if atd[s]]; per = [len(sub[s] & MP) for s in cems]; c3 = len(set().union(*[sub[s] for s in cems]) & MP); r3 = len(sub[rf[0]] & MP)
    rows.append((c, len(cem), len(cumall), len(rfall), cm, rm, st.median(per), c3, r3))
    a_all.append(len(cumall)); b_all.append(len(rfall)); a_cum.append(cm); b_cum.append(rm); a_med.append(st.median(per)); b_sub.append(r3); a_c3.append(c3)
if SET == "genomad":
    v1 = {r["cow"]: r for r in rd(f"{T}/V1b_genomad_percow_richness.tsv")}
    assert all(int(v1[r[0]]["cemg_cumulative_full"]) == r[2] and int(v1[r[0]]["rf_full"]) == r[3] for r in rows); say("BASELINE per-cow all-vOTU richness == V1b_genomad_percow_richness.tsv (9 cows): OK")
with open(f"{T}/V1c_{SET}_percow_mediumplus.tsv", "w") as o:
    o.write("cow\tn_cemg_plates\tcemg_cum_all_vOTUs\trf_all_vOTUs\tcemg_cum_ge_medium\trf_ge_medium\tcemg_median_per_plate_3M_ge_medium\tcemg_cum_3M_ge_medium\trf_3M_ge_medium\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
def test(lab, a, b, key):
    w = exact_wilcoxon(a, b); g = sum(x > y for x, y in zip(a, b)); l = sum(x < y for x, y in zip(a, b))
    met(f"{key}_median_CEMG", st.median(a)); met(f"{key}_median_RF", st.median(b)); met(f"{key}_CEMG_gt_RF_cows", f"{g}/9"); met(f"{key}_ties", 9 - g - l); met(f"{key}_exact_p", f"{w['p']:.4f}")
    say(f"  {lab}: median {st.median(a)} vs {st.median(b)}; CEMG>RF {g}/9 (ties {9-g-l}); exact two-sided p = {w['p']:.4f} (n non-zero = {w['n']})")
test("per-cow cumulative >= medium richness, full depth", a_cum, b_cum, "mp_full_cum")
test("per-cow >= medium richness at 3 M, CEMG per-plate median", a_med, b_sub, "mp_3M_median")
test("per-cow >= medium richness at 3 M, CEMG cumulative over plates", a_c3, b_sub, "mp_3M_cum")
# completeness
def comp(sel):
    x = [float(Q[v]["completeness"]) for v in tag if tag[v] in sel and Q[v]["completeness"] not in ("NA", "")]
    n_all = sum(1 for v in tag if tag[v] in sel)
    if len(x) < 4: return n_all, len(x), "NA", "NA", "NA", "NA"
    q1, _, q3 = st.quantiles(x, n=4, method="exclusive")
    return n_all, len(x), round(st.median(x), 2), round(q1, 2), round(q3, 2), round(100 * sum(v >= 50 for v in x) / len(x), 2)
for lab, sel in (("CEMG_arm", {"CEMG-only", "shared"}), ("RF_arm", {"RF-only", "shared"}), ("CEMG-only", {"CEMG-only"}), ("RF-only", {"RF-only"}), ("shared", {"shared"})):
    n_all, n, m, q1, q3, p50 = comp(sel)
    met(f"completeness_{lab}_n_vOTUs", n_all); met(f"completeness_{lab}_n_estimated", n); met(f"completeness_{lab}_median", m); met(f"completeness_{lab}_IQR", f"{q1}-{q3}"); met(f"completeness_{lab}_pct_ge50", p50)
    say(f"  CheckV completeness {lab}: {n} of {n_all} vOTUs with an estimate; median {m}%, IQR {q1}-{q3}; >= 50% complete: {p50}% of estimated")
with open(f"{T}/V1c_{SET}_metrics.tsv", "w") as o:
    o.write("metric\tvalue\n")
    for k, v in MET: o.write(f"{k}\t{v}\n")
say("DONE_OK"); out.close()
