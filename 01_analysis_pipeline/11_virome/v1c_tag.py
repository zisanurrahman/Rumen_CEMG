#!/usr/bin/env python3
"""Tag pooled clusters of the harmonised (geNomad-only, both arms) catalogue.
Inputs: pooled aniclust clusters (rep<TAB>members), per-arm catalogues' rep ids, per-arm aniclust clusters.
Every member must belong to exactly one arm; every per-arm rep must appear exactly once in the pooled clustering."""
import sys, collections
pooled, cemg_arm_clusters, rf_arm_clusters, out_mem, out_sum = sys.argv[1:6]

def read_clusters(p):
    d = {}
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        assert len(f) == 2 and f[0], (p, l)
        mem = f[1].split(",")
        assert f[0] in mem, (p, f[0])
        assert f[0] not in d, (p, "dup rep", f[0])
        d[f[0]] = mem
    return d

ca = read_clusters(cemg_arm_clusters)
ra = read_clusters(rf_arm_clusters)
assert all("_CEMG_" in r for r in ca), "CEMG arm rep without _CEMG_"
assert not any("_CEMG_" in r for r in ra), "RF arm rep with _CEMG_"
pc = read_clusters(pooled)
seen = collections.Counter(m for mem in pc.values() for m in mem)
assert all(v == 1 for v in seen.values()), "member in >1 pooled cluster"
assert set(seen) == set(ca) | set(ra), ("pooled members != per-arm reps", len(set(seen)), len(ca), len(ra))

def cow(contig):
    c = contig.split("_")[0]
    assert c in {f"C{i}" for i in range(1, 10)}, contig
    return c

tags = collections.Counter()
with open(out_mem, "w") as o:
    o.write("votu_id\tsource_tag\trep_arm\tn_cemg_reps\tn_rf_reps\tn_cemg_contigs\tn_rf_contigs\tcemg_cows\trf_cows\tmembers_arm_reps\n")
    for rep, mem in pc.items():
        cr = [m for m in mem if m in ca]; rr = [m for m in mem if m in ra]
        assert len(cr) + len(rr) == len(mem)
        cc = [x for m in cr for x in ca[m]]; rc = [x for m in rr for x in ra[m]]
        tag = "shared" if cr and rr else ("CEMG-only" if cr else "RF-only")
        tags[tag] += 1
        o.write("\t".join(map(str, [rep, tag, "CEMG" if rep in ca else "RF", len(cr), len(rr), len(cc), len(rc),
                ",".join(sorted({cow(x) for x in cc}, key=lambda c: int(c[1:]))),
                ",".join(sorted({cow(x) for x in rc}, key=lambda c: int(c[1:]))), ",".join(mem)])) + "\n")
n = sum(tags.values()); assert n == len(pc)
with open(out_sum, "w") as s:
    s.write(f"per_arm_vOTUs\tCEMG={len(ca)}\tRF={len(ra)}\n")
    s.write(f"harmonised_vOTUs\t{n}\n")
    for t in ("CEMG-only", "RF-only", "shared"):
        s.write(f"{t}\t{tags[t]}\t{100*tags[t]/n:.1f}%\n")
print(open(out_sum).read())
