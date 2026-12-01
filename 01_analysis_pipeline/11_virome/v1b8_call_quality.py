#!/usr/bin/env python3
"""Call quality of geNomad-only / VS2-only / both contigs, per arm (CEMG, RF).
Inputs (copied unchanged from the HPC output directory into PULL, layout below):
  PULL/{ARM}/contig_callers.tsv              v1b3_{ARM}_union/contig_callers.tsv (contig, genomad 0/1, vs2 0/1; no header)
  PULL/{ARM}/checkv_pass1.tsv                v1b3_{ARM}_union/checkv_quality_summary_pass1.tsv (CheckV on full contigs)
  PULL/{ARM}/votu_clusters.tsv               v1b3_{ARM}_union/votu_clusters.tsv (rep \t members)
  PULL/{ARM}/gmd/{COW}_min1500_calibrated_aggregated_classification.tsv and _aggregated_ (v1b2, geNomad 1.12.0)
  PULL/{ARM}/vs2/{COW}/iter-0/all-fullseq-proba.tsv   (v1b1, VS2 2.2.4, a3 recipe; per-contig full-sequence group scores)
Writes tables/caller_call_quality.tsv (arm, class, metric, value) and tables/V1b_call_quality_long.tsv (per contig).
usage: v1b8_call_quality.py PULL TABLES"""
import csv, sys, os, re, statistics as st, collections
PULL, T = sys.argv[1], sys.argv[2]
COWS = [f"C{i}" for i in range(1, 10)]
CK_COLS = ["contig_id", "contig_length", "provirus", "proviral_length", "gene_count", "viral_genes", "host_genes",
           "checkv_quality", "miuvig_quality", "completeness", "completeness_method", "contamination", "kmer_freq", "warnings"]
TIERS = ["Complete", "High-quality", "Medium-quality", "Low-quality", "Not-determined"]
out_rows, long_rows = [], []
LOG = open(f"{T}/V1b_call_quality_SUMMARY.txt", "w")
def say(*a):
    s = " ".join(map(str, a)); print(s); LOG.write(s + "\n")
def med(x): return round(st.median(x), 4) if x else "NA"
def pct(k, n): return round(100 * k / n, 1) if n else "NA"
for ARM in ("CEMG", "RF"):
    D = f"{PULL}/{ARM}"
    cls = {}
    for l in open(f"{D}/contig_callers.tsv"):
        c, g, v = l.rstrip("\n").split("\t"); assert g in "01" and v in "01" and (g, v) != ("0", "0"), l
        assert c not in cls, ("duplicate contig", c)
        cls[c] = {"10": "genomad_only", "01": "vs2_only", "11": "both"}[g + v]
    with open(f"{D}/checkv_pass1.tsv") as f:
        rd = csv.DictReader(f, delimiter="\t"); assert rd.fieldnames == CK_COLS, rd.fieldnames
        ck = {r["contig_id"]: r for r in rd}
    assert set(ck) == set(cls), (ARM, "CheckV pass1 ids != contig_callers", len(ck), len(cls))
    gs, gsu, gcl = {}, {}, {}
    for cow in COWS:
        for fn, dd in ((f"{cow}_min1500_calibrated_aggregated_classification.tsv", gs), (f"{cow}_min1500_aggregated_classification.tsv", gsu)):
            with open(f"{D}/gmd/{fn}") as f:
                rd = csv.DictReader(f, delimiter="\t"); assert rd.fieldnames == ["seq_name", "chromosome_score", "plasmid_score", "virus_score"], rd.fieldnames
                for r in rd:
                    assert r["seq_name"] not in dd; dd[r["seq_name"]] = float(r["virus_score"])
                    if dd is gs: gcl[r["seq_name"]] = (float(r["chromosome_score"]), float(r["plasmid_score"]), float(r["virus_score"]))
    vs = {}
    for cow in COWS:
        with open(f"{D}/vs2/{cow}/iter-0/all-fullseq-proba.tsv") as f:
            rd = csv.DictReader(f, delimiter="\t"); assert rd.fieldnames[0] == "seqname" and set(rd.fieldnames[1:]) == {"dsDNAphage", "ssDNA"}, rd.fieldnames
            for r in rd: assert r["seqname"] not in vs; vs[r["seqname"]] = max(float(r["dsDNAphage"]), float(r["ssDNA"]))
    miss_g = [c for c in cls if c not in gs]; assert not miss_g, (ARM, "contigs without geNomad score", len(miss_g), miss_g[:3])
    # per-contig table
    for c, k in cls.items():
        r = ck[c]
        long_rows.append([ARM, c, k, r["contig_length"], r["gene_count"], r["viral_genes"], r["host_genes"], r["checkv_quality"], r["contamination"],
                          r["provirus"], f"{gs[c]:.4f}", f"{gsu[c]:.4f}", f"{vs[c]:.3f}" if c in vs else "NA"])
    cnt = collections.Counter(cls.values())
    say(f"{ARM}: contigs {len(cls)}: " + ", ".join(f"{k} {cnt[k]}" for k in ("genomad_only", "vs2_only", "both")))
    for k in ("genomad_only", "vs2_only", "both"):
        cs = [c for c in cls if cls[c] == k]; n = len(cs)
        vg = [int(ck[c]["viral_genes"]) for c in cs]; hg = [int(ck[c]["host_genes"]) for c in cs]
        L = [int(ck[c]["contig_length"]) for c in cs]
        cont = [float(ck[c]["contamination"]) for c in cs if ck[c]["contamination"] not in ("", "NA")]
        tier = collections.Counter(ck[c]["checkv_quality"] for c in cs); assert set(tier) <= set(TIERS), tier
        add = lambda m, v: out_rows.append([ARM, k, m, v])
        add("n_contigs", n)
        add("length_median_bp", med(L))
        add("checkv_viral_genes_median", med(vg)); add("checkv_host_genes_median", med(hg))
        add("pct_zero_viral_genes", pct(sum(v == 0 for v in vg), n))
        add("pct_host_gt_viral_genes", pct(sum(h > v for v, h in zip(vg, hg)), n))
        for t in TIERS: add(f"pct_tier_{t}", pct(tier[t], n))
        add("pct_ge_medium", pct(tier["Complete"] + tier["High-quality"] + tier["Medium-quality"], n))
        add("contamination_median_pct", med(cont)); add("pct_contamination_gt0", pct(sum(x > 0 for x in cont), len(cont)))
        add("pct_checkv_provirus", pct(sum(ck[c]["provirus"] == "Yes" for c in cs), n))
        g = [gs[c] for c in cs]
        add("genomad_virus_score_calibrated_median", med(g)); add("pct_genomad_calibrated_ge_0.7", pct(sum(x >= 0.7 for x in g), n))
        add("genomad_virus_score_uncalibrated_median", med([gsu[c] for c in cs]))
        top = collections.Counter(("chromosome", "plasmid", "virus")[max(range(3), key=lambda i: gcl[c][i])] for c in cs)
        for t in ("chromosome", "plasmid", "virus"): add(f"pct_genomad_calibrated_top_{t}", pct(top[t], n))
        add("genomad_chromosome_score_calibrated_median", med([gcl[c][0] for c in cs])); add("genomad_plasmid_score_calibrated_median", med([gcl[c][1] for c in cs]))
        v2 = [vs[c] for c in cs if c in vs]
        add("pct_scored_by_vs2_fullseq", pct(len(v2), n)); add("vs2_max_score_median_scored", med(v2)); add("pct_vs2_max_ge_0.5_of_scored", pct(sum(x >= 0.5 for x in v2), len(v2)))
        say(f"  {k}: n {n}; median len {med(L)}; viral genes median {med(vg)}, host {med(hg)}; zero viral {pct(sum(v == 0 for v in vg), n)}%; "
            f"host>viral {pct(sum(h > v for v, h in zip(vg, hg)), n)}%; >=medium {pct(tier['Complete'] + tier['High-quality'] + tier['Medium-quality'], n)}%; "
            f"geNomad calibrated median {med(g)}; VS2 scored {pct(len(v2), n)}%, median {med(v2)}")
    # vOTU level: share of union vOTUs with no geNomad member (context: 18,205 of 25,530 CEMG published)
    nogm = nvs = tot = 0
    for l in open(f"{D}/votu_clusters.tsv"):
        rep, mem = l.rstrip("\n").split("\t"); tot += 1
        base = []
        for m in mem.split(","):
            if m in cls: base.append(m)
            else:
                b = re.sub(r"_\d+$", "", m); assert b in cls, (ARM, "unmapped member", m); base.append(b)
        nogm += not any(cls[b] in ("genomad_only", "both") for b in base); nvs += not any(cls[b] in ("vs2_only", "both") for b in base)
    out_rows.append([ARM, "vOTU_level", "union_vOTUs", tot]); out_rows.append([ARM, "vOTU_level", "vOTUs_no_genomad_member", nogm])
    out_rows.append([ARM, "vOTU_level", "pct_vOTUs_no_genomad_member", pct(nogm, tot)]); out_rows.append([ARM, "vOTU_level", "vOTUs_no_vs2_member", nvs])
    say(f"  {ARM} union vOTUs {tot}: no geNomad member {nogm} ({pct(nogm, tot)}%), no VS2 member {nvs} ({pct(nvs, tot)}%)")
with open(f"{T}/caller_call_quality.tsv", "w") as o:
    o.write("arm\tclass\tmetric\tvalue\n")
    for r in out_rows: o.write("\t".join(map(str, r)) + "\n")
with open(f"{T}/V1b_call_quality_long.tsv", "w") as o:
    o.write("arm\tcontig\tclass\tlength\tcheckv_gene_count\tcheckv_viral_genes\tcheckv_host_genes\tcheckv_quality\tcheckv_contamination\tcheckv_provirus\tgenomad_virus_score_calibrated\tgenomad_virus_score_uncalibrated\tvs2_fullseq_max_score\n")
    for r in long_rows: o.write("\t".join(map(str, r)) + "\n")
say("DONE_OK"); LOG.close()
