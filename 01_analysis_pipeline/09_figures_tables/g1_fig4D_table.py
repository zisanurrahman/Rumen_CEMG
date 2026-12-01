#!/usr/bin/env python3
"""Fig 4D table: GTDB R232 phylum of the 412 genomes, six most abundant + Other."""
import csv, sys, collections
RC = sys.argv[1]
M = list(csv.DictReader(open(f"{RC}/Catalog/RumenCEMG_412reps_master.tsv"), delimiter="\t")); assert len(M) == 412
c = collections.Counter(next(t[3:] for t in r["gtdb_taxonomy"].split(";") if t.startswith("p__")) for r in M)
top = [p for p, _ in sorted(c.items(), key=lambda z: (-z[1], z[0]))[:6]]; print("tie at rank 6-7:", sorted(c.items(), key=lambda z: (-z[1], z[0]))[5:7])
with open(f"{RC}/Revision_2026-11-18/tables/G1_fig4D_phyla.tsv", "w") as o:
    o.write("phylum\tn\n")
    for p in top: o.write(f"{p}\t{c[p]}\n")
    o.write(f"Other\t{sum(v for p, v in c.items() if p not in top)}\n")
print(c.most_common())
