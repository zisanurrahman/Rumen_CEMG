#!/usr/bin/env python3
"""Fig 7E values on the EXTENDED CEMG catalogue (geNomad UNION VirSorter2), from the host table
host/cemg_votu_host_final.tsv (md5 9831553257f16c4e2371195b26b9efca).
Writes tables/V1_Fig7E_host_links.tsv (evidence, host_kind, n_vOTU_links)."""
import csv, os, glob, hashlib, collections
V = os.path.expandvars("${PROJECT_DIR}/virome_cemg"); T = os.path.expandvars("${PROJECT_DIR}/revision_2026-11-18/tables")
p = f"{V}/host/cemg_votu_host_final.tsv"
assert hashlib.md5(open(p, "rb").read()).hexdigest() == "9831553257f16c4e2371195b26b9efca"
h = list(csv.DictReader(open(p), delimiter="\t"))
reps = {os.path.basename(x)[:-3] for x in glob.glob(os.path.expandvars("${PROJECT_DIR}/results/catalog/drep_combined/dereplicated_genomes/*.fa"))}
assert len(reps) == 412
def kind(g):
    if g in reps: return "host genome (412 representatives)"
    if "provirus" in g: return "provirus contig"
    return "unbinned or other contig"
direct = [r for r in h if r["method"] in ("CRISPR", "prophage") or r["tier"] in ("1", "4")]
c = collections.Counter((r["method"], kind(r["host_gid"])) for r in direct)
ip = [r for r in h if r["method"] == "iPHoP"]; ip90 = [r for r in ip if float(r["score"] or 0) >= 90]
assert len(direct) == 413 and sum(v for (m, _), v in c.items() if m == "CRISPR") == 365 and sum(v for (m, _), v in c.items() if m == "prophage") == 48
assert len(ip) == 13031 and len(ip90) == 13031
with open(f"{T}/V1_Fig7E_host_links.tsv", "w") as o:
    o.write("evidence\thost_kind\tn_vOTUs\n")
    for (m, k), v in sorted(c.items()): o.write(f"{m}\t{k}\t{v}\n")
    o.write(f"iPHoP\tgenus-level prediction (score >= 90)\t{len(ip90)}\n")
print(open(f"{T}/V1_Fig7E_host_links.tsv").read()); print("DONE_OK")
