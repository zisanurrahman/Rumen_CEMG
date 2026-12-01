#!/usr/bin/env python3
"""Genome recovery (G1), MIMAG quality (M1) and depth checks (D1). HPC; read-only on inputs; writes to the tables directory.
G1: per cow and arm bins / MAGs (>=50/<=10) / HQ (>=90/<=5) / NC (>=95/<=5) from CheckM2 quality_report.tsv.
M1: full MIMAG HQ (>90, <5, 5S+16S+23S, >=18 tRNA) for all 412 representatives, Bakta .tsv parsed.
D1: re-scan jgi depth tables (depth rule), list flagged contigs >= 1500 bp, locate in DAS_Tool bins, MAGs and the 412."""
import csv, os, re, glob, math, statistics as st, collections, sys
B = os.path.expandvars("${PROJECT_DIR}")
OUT = f"{B}/revision_2026-11-18/tables"
COWS = [f"C{i}" for i in range(1, 10)]
def q(p):
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    return {r["Name"]: (float(r["Completeness"]), float(r["Contamination"])) for r in rows}
C = q(f"{B}/results/catalog/checkm2/quality_report.tsv"); R = q(f"{B}/results/catalog/rf_checkm2/quality_report.tsv")
assert len(C) == 827 and len(R) == 71, (len(C), len(R))
assert len(os.listdir(f"{B}/results/catalog/tagged_bins")) == 827 and len(os.listdir(f"{B}/results/catalog/rf_tagged_bins")) == 71
mq = lambda v: v[0] >= 50 and v[1] <= 10; hq = lambda v: v[0] >= 90 and v[1] <= 5; nc = lambda v: v[0] >= 95 and v[1] <= 5
cow = lambda n: re.match(r"(C\d)_", n).group(1)
with open(f"{OUT}/G1_checkm2_bins_both_arms.tsv", "w") as o:
    o.write("bin\tarm\tcow\tcompleteness\tcontamination\tis_MAG_50_10\tis_HQ_90_5\tis_NC_95_5\n")
    for arm, D in (("CEMG", C), ("RF", R)):
        for n in sorted(D):
            v = D[n]; o.write(f"{n}\t{arm}\t{cow(n)}\t{v[0]}\t{v[1]}\t{int(mq(v))}\t{int(hq(v))}\t{int(nc(v))}\n")
print("G1 totals: CEMG bins", len(C), "MAGs", sum(map(mq, C.values())), "| RF bins", len(R), "MAGs", sum(map(mq, R.values())))
# ---- M1 ----
man = list(csv.DictReader(open(f"{B}/results/annotation/manifest/genome_manifest.tsv"), delimiter="\t"))
assert len(man) == 412
base = collections.Counter((r["origin"], r["mimag_tier"]) for r in man)
print("M1 baseline (genome_manifest.tsv mimag_tier):", dict(base))
reps = sorted(f[:-3] for f in os.listdir(f"{B}/results/catalog/drep_combined/dereplicated_genomes") if f.endswith(".fa"))
assert len(reps) == 412 and set(reps) == {r["genome_id"] for r in man}
def bakta(g):
    p = f"{B}/results/annotation/bakta/{g}/{g}.tsv"
    ntrna = 0; r = collections.Counter(); hdr = None
    for ln in open(p):
        if ln.startswith("#"):
            if ln.startswith("#Sequence Id"): hdr = ln[1:].rstrip("\n").split("\t")
            continue
        assert hdr, p
        f = dict(zip(hdr, ln.rstrip("\n").split("\t")))
        if f["Type"] == "tRNA": ntrna += 1
        elif f["Type"] == "rRNA":
            prod = f["Product"]
            for k in ("5S", "16S", "23S"):
                if re.search(rf"\b{k}\b", prod): r[k] += 1
    return ntrna, r
with open(f"{OUT}/M1_full_mimag_412.tsv", "w") as o:
    o.write("genome_id\torigin\tcheckm2_completeness\tcheckm2_contamination\tn_tRNA\tn_tRNA_distinct_aa\trRNA_5S\trRNA_16S\trRNA_23S\tcheckm2_HQ_90_5\tfull_MIMAG_HQ\n")
    cnt = collections.Counter()
    for g in reps:
        origin = "CEMG" if "_CEMG_" in g else "RF"; assert origin == {r["genome_id"]: r["origin"] for r in man}[g]
        comp, con = (C if origin == "CEMG" else R)[g]
        nt, r = bakta(g)
        full = comp > 90 and con < 5 and r["5S"] > 0 and r["16S"] > 0 and r["23S"] > 0 and nt >= 18
        cnt[(origin, "checkm2HQ")] += hq((comp, con)); cnt[(origin, "fullHQ")] += full; cnt[(origin, "n")] += 1
        o.write(f"{g}\t{origin}\t{comp}\t{con}\t{nt}\tNA\t{r['5S']}\t{r['16S']}\t{r['23S']}\t{int(hq((comp, con)))}\t{int(full)}\n")
print("M1:", dict(cnt))
# ---- D1 ----
flag = []
for f in sorted(glob.glob(f"{B}/results/bins/cemg_per_cow/C*/depth.txt") + glob.glob(f"{B}/results/bins/rf_diffcov/C*_spades/depth.txt")):
    arm = "CEMG" if "cemg_per_cow" in f else "RF"; cw = re.search(r"/(C\d)(_spades)?/depth.txt", f).group(1)
    with open(f) as fh:
        h = fh.readline().rstrip("\n").split("\t"); isvar = [c.endswith("var") for c in h]
        assert h[0] == "contigName" and h[1] == "contigLen", h[:3]
        for ln in fh:
            x = ln.rstrip("\n").split("\t")
            if int(float(x[1])) < 1500: continue
            bad = hi = False; why = []
            for i in range(2, len(x)):
                s = x[i].lower()
                v = float("nan") if ("nan" in s or "inf" in s) else float(x[i])
                if math.isnan(v) or v < 0: bad = True; why.append(f"{h[i]}={x[i]}")
                elif (i >= 3 and isvar[i] and v > 1e12) or (not (i >= 3 and isvar[i]) and v > 1e6): hi = True; why.append(f"{h[i]}={x[i]}")
            if bad or hi: flag.append((arm, cw, x[0], int(float(x[1])), "neg_or_nonfinite" if bad else "overflow_high", ";".join(why[:4])))
print("D1 flagged contigs >=1500:", len(flag))
c2b = {}
for arm, pat in (("CEMG", f"{B}/results/bins/cemg_per_cow/C*/dastool/das_tool_DASTool_contig2bin.tsv"), ("RF", f"{B}/results/bins/rf_diffcov/C*_spades/dastool/das_tool_DASTool_contig2bin.tsv")):
    for p in glob.glob(pat):
        cw = re.search(r"/(C\d)(_spades)?/dastool", p).group(1)
        for ln in open(p):
            a = ln.rstrip("\n").split("\t"); c2b[(arm, cw, a[0])] = a[1]
# header scan of every tagged bin (independent of contig2bin naming)
hdr2bin = {}
for arm, d in (("CEMG", "tagged_bins"), ("RF", "rf_tagged_bins")):
    for fa in glob.glob(f"{B}/results/catalog/{d}/*.fa"):
        b = os.path.basename(fa)[:-3]
        for ln in open(fa):
            if ln.startswith(">"): hdr2bin.setdefault(ln[1:].split()[0], []).append(b)
repset = set(reps)
with open(f"{OUT}/D1_depth_overflow_contigs.tsv", "w") as o:
    o.write("arm\tcow\tcontig\tlength\tflag\tvalues\tdastool_bin\ttagged_bin_by_header\tin_bin\tbin_is_MAG_50_10\tbin_is_412_rep\n")
    for arm, cw, ctg, L, fl, why in flag:
        db = c2b.get((arm, cw, ctg), "")
        hb = [b for k, bs in hdr2bin.items() if (k == ctg or k.endswith("_" + ctg)) and k.startswith(cw + "_") for b in bs]
        hb = [b for b in hb if ("_CEMG_" in b) == (arm == "CEMG")]
        assert len(hb) <= 1, (ctg, hb)
        tb = hb[0] if hb else ""
        if db: assert tb, ("contig2bin says binned but no tagged header", arm, cw, ctg, db)
        D = C if arm == "CEMG" else R
        o.write(f"{arm}\t{cw}\t{ctg}\t{L}\t{fl}\t{why}\t{db}\t{tb}\t{int(bool(tb))}\t{int(bool(tb) and mq(D[tb]))}\t{int(tb in repset)}\n")
print("D1 written")
print("DONE_OK")
