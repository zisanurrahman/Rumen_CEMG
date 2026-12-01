#!/usr/bin/env python3
"""Genome recovery on the MAG basis (>= 50% / <= 10%). Inputs: tables/G1_checkm2_bins_both_arms.tsv (from the two
CheckM2 quality_report.tsv files, g1m1d1_compute.py), per_sample_readstats.tsv (read pairs per library;
CEMG = plates that entered the co-assembly, RF = dehosted pairs) and the bin-basis genome-recovery table (baseline +
library counts). Outputs: tables/G1_percow_recovery.tsv, tables/Table_S3_v15.csv, tables/G1_fig4_points.tsv."""
import csv, sys, statistics as st, collections
RC = sys.argv[1]; V = f"{RC}/Revision_2026-11-18"; T = f"{V}/tables"
COWS = [f"C{i}" for i in range(1, 10)]
bins = list(csv.DictReader(open(f"{T}/G1_checkm2_bins_both_arms.tsv"), delimiter="\t"))
assert len(bins) == 898
rs = list(csv.DictReader(open(f"{V}/logs/pulls/inputs/per_sample_readstats.tsv"), delimiter="\t"))
asm = collections.defaultdict(int); nlib = collections.Counter()
for r in rs:
    if r["type"] == "CEMG": asm[("CEMG", r["cow"])] += int(r["read_pairs"]); nlib[r["cow"]] += 1
    elif r["type"] == "RF" and r["sample_label"] == "dehosted": asm[("RF", r["cow"])] += int(r["read_pairs"])
pcs = {r["cow"]: r for r in csv.DictReader(open(f"{V}/logs/pulls/inputs/per_cow_summary.tsv"), delimiter="\t")}
for c in COWS:
    assert abs(asm[("CEMG", c)] / 1e6 - float(pcs[c]["cemg_pairs_M"])) < 0.006, c
    assert abs(asm[("RF", c)] / 1e6 - float(pcs[c]["rf_dehosted_pairs_M"])) < 0.006, c
assert round(asm[("CEMG", "C5")] / 1e6, 2) == 140.48 and nlib["C5"] == 10
s3 = list(csv.reader(open(f"{RC}/Manuscript/v14_tracked/Tables/Table S3.csv")))
hdr = s3[1]; s3r = {r[0]: dict(zip(hdr, r)) for r in s3[2:] if r and r[0].startswith("C")}
f = lambda x: float(x)
rows = []
for arm in ("CEMG", "RF"):
    for c in COWS:
        b = [r for r in bins if r["arm"] == arm and r["cow"] == c]
        m = [r for r in b if r["is_MAG_50_10"] == "1"]; hq = [r for r in m if r["is_HQ_90_5"] == "1"]; nc = [r for r in m if r["is_NC_95_5"] == "1"]
        pairs = asm[(arm, c)] / 1e6
        rows.append(dict(arm=arm, cow=c, bins=len(b), MAGs=len(m), HQ=len(hq), NC=len(nc),
                         median_completeness_MAGs=round(st.median(f(r["completeness"]) for r in m), 1) if m else "NA",
                         median_completeness_bins=round(st.median(f(r["completeness"]) for r in b), 1) if b else "NA",
                         assembly_read_pairs_M=round(pairs, 2), MAGs_per_100M=round(100 * len(m) / pairs, 1),
                         read_pairs_M_per_HQ_MAG=round(pairs / len(hq), 2) if hq else "NA"))
        # baseline: bin-basis values reproduce the earlier table
        if arm == "CEMG":
            assert len(b) == int(s3r[c]["CEMG_bins"]) and len(hq) == int(s3r[c]["CEMG_HQ_bins"]) and len(nc) == int(s3r[c]["CEMG_near_complete_bins"]), c
            assert abs(rows[-1]["median_completeness_bins"] - f(s3r[c]["CEMG_median_completeness"])) < 0.051, (c, rows[-1]["median_completeness_bins"])
        else:
            assert len(b) == int(s3r[c]["RF_bins"]) and len(hq) == int(s3r[c]["RF_HQ_bins"]) and len(nc) == int(s3r[c]["RF_near_complete_bins"]), c
            assert abs(rows[-1]["median_completeness_bins"] - f(s3r[c]["RF_median_completeness"])) < 0.051, (c, rows[-1]["median_completeness_bins"])
print("BASELINE per-cow bins / HQ / NC / median completeness (bin basis) reproduce v14 Table S3: OK")
with open(f"{T}/G1_percow_recovery.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
tot = {a: {k: sum(r[k] for r in rows if r["arm"] == a) for k in ("bins", "MAGs", "HQ", "NC")} for a in ("CEMG", "RF")}
print(tot)
assert (tot["CEMG"]["bins"], tot["CEMG"]["MAGs"], tot["RF"]["bins"], tot["RF"]["MAGs"]) == (827, 721, 71, 51)
med = {a: st.median(f(r["completeness"]) for r in bins if r["arm"] == a and r["is_MAG_50_10"] == "1") for a in ("CEMG", "RF")}
assert round(med["CEMG"], 1) == 94.5 and round(med["RF"], 1) == 72.3, med
per = {a: [r["MAGs_per_100M"] for r in rows if r["arm"] == a] for a in ("CEMG", "RF")}
per_exact = {a: [100 * r["MAGs"] / r["assembly_read_pairs_M"] for r in rows if r["arm"] == a] for a in ("CEMG", "RF")}
summ = [f"CEMG: bins {tot['CEMG']['bins']}, MAGs {tot['CEMG']['MAGs']}, HQ {tot['CEMG']['HQ']} ({100*tot['CEMG']['HQ']/tot['CEMG']['MAGs']:.1f}% of MAGs), NC {tot['CEMG']['NC']} ({100*tot['CEMG']['NC']/tot['CEMG']['MAGs']:.1f}%), median completeness of MAGs {med['CEMG']:.1f}%",
        f"RF: bins {tot['RF']['bins']}, MAGs {tot['RF']['MAGs']}, HQ {tot['RF']['HQ']} ({100*tot['RF']['HQ']/tot['RF']['MAGs']:.1f}%), NC {tot['RF']['NC']} ({100*tot['RF']['NC']/tot['RF']['MAGs']:.1f}%), median completeness of MAGs {med['RF']:.1f}%",
        f"MAGs per 100 M assembly read pairs (mean +/- sample SD over 9 cows): CEMG {st.mean(per_exact['CEMG']):.1f} +/- {st.stdev(per_exact['CEMG']):.1f}; RF {st.mean(per_exact['RF']):.1f} +/- {st.stdev(per_exact['RF']):.1f}; ratio {st.mean(per_exact['CEMG'])/st.mean(per_exact['RF']):.1f}x",
        f"pooled read pairs per HQ MAG: CEMG {sum(asm[('CEMG',c)] for c in COWS)/1e6/tot['CEMG']['HQ']:.2f} M; RF {sum(asm[('RF',c)] for c in COWS)/1e6/tot['RF']['HQ']:.2f} M; ratio {(sum(asm[('RF',c)] for c in COWS)/tot['RF']['HQ'])/(sum(asm[('CEMG',c)] for c in COWS)/tot['CEMG']['HQ']):.1f}x"]
open(f"{T}/G1_SUMMARY.txt", "w").write("\n".join(summ) + "\n"); print("\n".join(summ))
# genome-recovery table
cols = ["Cow_ID", "CEMG_libraries_sequenced", "CEMG_libraries_assembled", "CEMG_read_pairs_M_sequenced", "CEMG_read_pairs_M_assembled", "CEMG_bins", "CEMG_MAGs", "CEMG_HQ_MAGs", "CEMG_near_complete_MAGs", "CEMG_median_completeness_MAGs",
        "RF_libraries", "RF_read_pairs_M", "RF_contigs", "RF_total_Mbp", "RF_N50", "RF_bins", "RF_MAGs", "RF_HQ_MAGs", "RF_near_complete_MAGs", "RF_median_completeness_MAGs",
        "CEMG_MAGs_per_100M_pairs", "RF_MAGs_per_100M_pairs", "CEMG_read_pairs_M_per_HQ_MAG", "RF_read_pairs_M_per_HQ_MAG"]
R = {(r["arm"], r["cow"]): r for r in rows}
with open(f"{T}/Table_S3_v15.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["Table S3: Per-animal sequencing, assembly and genome recovery for culture-enriched (CEMG) and direct rumen fluid (RF) metagenomes. MAGs = DAS_Tool bins with CheckM2 completeness >= 50% and contamination <= 10%; HQ >= 90%/<= 5%; near-complete >= 95%/<= 5%. Read pairs per 100 M and per HQ MAG use the read pairs that entered each assembly. For cow C5 the duplicate FAA plate (C5_FAA, 0.31 M pairs, a low-yield library) was sequenced but excluded from co-assembly and binning."] + [""] * (len(cols) - 1))
    w.writerow(cols)
    for c in COWS:
        a, b, s = R[("CEMG", c)], R[("RF", c)], s3r[c]
        w.writerow([c, s["CEMG_libraries"], nlib[c], s["CEMG_read_pairs_M"], a["assembly_read_pairs_M"], a["bins"], a["MAGs"], a["HQ"], a["NC"], a["median_completeness_MAGs"],
                    s["RF_libraries"], s["RF_read_pairs_M"], s["RF_contigs"], s["RF_total_Mbp"], s["RF_N50"], b["bins"], b["MAGs"], b["HQ"], b["NC"], b["median_completeness_MAGs"],
                    a["MAGs_per_100M"], b["MAGs_per_100M"], a["read_pairs_M_per_HQ_MAG"], b["read_pairs_M_per_HQ_MAG"]])
print("Table S3 v15 written")
