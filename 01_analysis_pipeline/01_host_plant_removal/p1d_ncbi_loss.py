#!/usr/bin/env python3
"""Plant-reference check, step 2 for the cows of p1a_plantref.sbatch (NCBI-rank genera, the labelling of the published
kreports): domain split of the plant-removed RF pairs and per-genus loss = removed / (removed + published retained)
clade reads, for genera at >= 0.01% and >= 0.1% of classified retained reads in the published RF kreport."""
import sys
RC = sys.argv[1]; RV = f"{RC}/Revision_2026-11-18"; OCT = f"{RC}/Revision_2026-10-21"
def kr(path):
    d = {}
    for ln in open(path):
        c = ln.rstrip("\n").split("\t")
        assert len(c) >= 6, path
        d[int(c[4])] = (c[3], int(c[1]), c[5].strip())
    return d
out = open(f"{RV}/tables/P1_genus_loss_ncbi_C5C6C7.tsv", "w")
out.write("cow\tgenus\ttaxid\tretained_clade\tremoved_clade\tloss_pct\tretained_relab_pct\n")
summ = open(f"{RV}/tables/P1_domain_split_C5C6C7.tsv", "w")
summ.write("cow\tremoved_pairs\tunclassified\tcellular_organisms_or_root_only\tBacteria\tArchaea\tEukaryota\tViruses\tbacteria_pct\tgenera_ge0.01_gt1pct_loss\tgenera_ge0.1_gt1pct_loss\tmax_loss_pct_ge0.01\tmax_loss_genus\n")
for cow in ("C5", "C6", "C7"):
    rem = kr(f"{RV}/tables/T10_P1_{cow}_plantremoved_public.kreport")
    pub = kr(f"{RV}/tables/P1_published_RF_kreports/{cow}_RF.kreport")
    n = int(open(f"{RV}/tables/T10_P1_{cow}_counts.tsv").read().split("\n")[1].split("\t")[4])
    tot = rem[0][1] + rem[1][1]; assert tot == n, (cow, tot, n)
    dom = {k: rem.get(t, ("", 0, ""))[1] for k, t in [("B", 2), ("A", 2157), ("E", 2759), ("V", 10239)]}
    upper = rem[1][1] - sum(dom.values())
    pubroot = pub[1][1]
    rows = []
    for t, (code, cl, name) in pub.items():
        if code != "G": continue
        r = rem.get(t, ("G", 0, name))[1]
        rows.append((name, t, cl, r, 100 * r / (cl + r), 100 * cl / pubroot))
    for t, (code, cl, name) in rem.items():   # genera only in the removed set
        if code == "G" and t not in pub:
            rows.append((name, t, 0, cl, 100.0, 0.0))
    for r in sorted(rows, key=lambda x: -x[4]):
        out.write(f"{cow}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.4f}\t{r[5]:.5f}\n")
    a = [r for r in rows if r[5] >= 0.01]; b = [r for r in rows if r[5] >= 0.1]
    mx = max(a, key=lambda x: x[4])
    summ.write(f"{cow}\t{n}\t{rem[0][1]}\t{upper}\t{dom['B']}\t{dom['A']}\t{dom['E']}\t{dom['V']}\t{100*dom['B']/n:.2f}\t"
               f"{sum(r[4] > 1 for r in a)}\t{sum(r[4] > 1 for r in b)}\t{mx[4]:.3f}\t{mx[0]}\n")
    print(cow, "ge0.01 genera:", len(a), "| >1% loss:", [(r[0], round(r[4], 2), round(r[5], 3)) for r in sorted(a, key=lambda x: -x[4]) if r[4] > 1][:15])
summ.close(); out.close()
print(open(f"{RV}/tables/P1_domain_split_C5C6C7.tsv").read())
old = [l for l in open(f"{OCT}/tables/T10_P1_domain_split.tsv") if l.startswith("C5\t")]
new = [l for l in open(f"{RV}/tables/P1_domain_split_C5C6C7.tsv") if l.startswith("C5\t")]
assert old == new, (old, new); print("BASELINE C5 domain split row identical to October T10_P1_domain_split.tsv: OK")
