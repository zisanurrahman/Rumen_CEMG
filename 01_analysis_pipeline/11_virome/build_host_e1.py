#!/usr/bin/env python3
"""Merge host-prediction tiers -> cemg_votu_host_final.tsv. Tier priority CRISPR > iPHoP > prophage.
Host attribution from CRISPR spacer / prophage source genome id (<gid>__...) mapped to GTDB lineage;
'unbinned__' sources have no MAG lineage. Optional iPHoP genus CSV folded in for vOTUs without CRISPR."""
import argparse, csv, re

def gid_of(query):
    # spacer/prophage query header: "<gid>__..."  -> gid
    return query.split("__", 1)[0] if "__" in query else query

def rank_from_lineage(lineage_str, prefix):
    """Pull one GTDB rank out of a ';'-joined lineage: 'p__' -> 'p__Bacillota'.

    iPHoP's "Host genus" column is a full GTDB lineage (d__Bacteria;p__...;g__Prevotella),
    so the rank is selected by prefix, not position.
    """
    if not lineage_str:
        return ""
    for tok in str(lineage_str).split(";"):
        tok = tok.strip()
        if tok.startswith(prefix):
            return tok
    return ""

def load_gtdb(path):
    """genome -> dict(phylum, genus, species). Columns are looked up by name, with a bounds
    check for short rows."""
    lut = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        if "genome" not in idx:
            raise SystemExit(f"FATAL: no 'genome' column in {path} (header={hdr})")

        def get(f, col):
            i = idx.get(col, -1)
            return f[i] if 0 <= i < len(f) else ""

        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0]:
                continue
            lut[get(f, "genome")] = {
                "phylum":  get(f, "phylum"),
                "genus":   get(f, "genus"),
                "species": get(f, "species"),
            }
    return lut

def lineage(gid, gtdb):
    if gid.startswith("unbinned"):
        return ("", "", "unbinned_contig")
    d = gtdb.get(gid)
    if not d:
        return ("", "", gid)
    return (d["phylum"], d["genus"], d["species"])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spacer", required=True)
    ap.add_argument("--prophage", required=True)
    ap.add_argument("--gtdb", required=True)
    ap.add_argument("--iphop", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    gtdb = load_gtdb(a.gtdb)
    host = {}  # votu -> dict(tier, method, host_gid, phylum, genus, species, score)

    # tier 1: CRISPR - bitscore-ranked, majority vote among the best-scoring hits.
    # The host is the genome with the most top-bitscore spacer hits; several spacers from the
    # same genome usually corroborate each other.
    from collections import Counter, defaultdict
    spacer_hits = defaultdict(list)        # votu -> [(bitscore, gid), ...]
    with open(a.spacer) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            q, votu = f[0], f[1]
            try:
                bits = float(f[13])        # outfmt 6 ... bitscore (last field)
            except (IndexError, ValueError):
                bits = 0.0
            spacer_hits[votu].append((bits, gid_of(q)))

    for votu, hits in spacer_hits.items():
        best = max(b for b, _ in hits)
        top = [g for b, g in hits if b >= best]          # all hits tied at the top
        counts = Counter(top)
        n_top = max(counts.values())
        # deterministic tie-break so the call does not depend on dict order
        gid = sorted(g for g, c in counts.items() if c == n_top)[0]
        ph, ge, sp = lineage(gid, gtdb)
        host[votu] = {"tier": 1, "method": "CRISPR", "host_gid": gid,
                      "phylum": ph, "genus": ge, "species": sp,
                      "score": f"bits={best:.1f};votes={n_top}/{len(top)};nhit={len(hits)}"}

    # tier 2: iPHoP genus (only for vOTUs lacking CRISPR)
    n_iphop = 0
    if a.iphop:
        try:
            with open(a.iphop) as fh:
                r = csv.reader(fh)
                header = next(r, None)
                # iPHoP cols: Virus, AAI to closest ..., Host genus, Confidence score, ...
                for row in r:
                    if len(row) < 3:
                        continue
                    votu = row[0].strip()
                    genus = row[2].strip() if len(row) > 2 else ""
                    score = row[3].strip() if len(row) > 3 else "NA"
                    if votu in host:
                        continue
                    # select by rank prefix, not position
                    ph = rank_from_lineage(genus, "p__")
                    ge = rank_from_lineage(genus, "g__") or (genus.split(";")[-1].strip() if genus else "")
                    host[votu] = {"tier": 2, "method": "iPHoP", "host_gid": "IMG_VR",
                                  "phylum": ph, "genus": ge, "species": "", "score": score}
                    n_iphop += 1
        except FileNotFoundError:
            pass

    # tier 4: prophage (only for vOTUs still unassigned)
    with open(a.prophage) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            q, votu = f[0], f[1]
            if votu in host:
                continue
            gid = gid_of(q)
            ph, ge, sp = lineage(gid, gtdb)
            host[votu] = {"tier": 4, "method": "prophage", "host_gid": gid,
                          "phylum": ph, "genus": ge, "species": sp, "score": "NA"}

    with open(a.out, "w") as o:
        o.write("vOTU\ttier\tmethod\thost_gid\thost_phylum\thost_genus\thost_species\tscore\n")
        for votu, d in sorted(host.items()):
            o.write(f"{votu}\t{d['tier']}\t{d['method']}\t{d['host_gid']}\t{d['phylum']}\t"
                    f"{d['genus']}\t{d['species']}\t{d['score']}\n")

    n_crispr = sum(1 for d in host.values() if d["method"] == "CRISPR")
    n_proph = sum(1 for d in host.values() if d["method"] == "prophage")
    from collections import Counter
    genera = Counter(d["genus"] for d in host.values() if d["genus"])
    phyla = Counter(d["phylum"] for d in host.values() if d["phylum"])
    with open(a.summary, "w") as s:
        s.write("STAGE E — host prediction (CEMG-scoped refs, NO RGI)\n")
        s.write(f"vOTUs with a host call: {len(host)}\n")
        s.write(f"  CRISPR (tier1, strain): {n_crispr}\n")
        s.write(f"  iPHoP (tier2, genus):   {n_iphop}\n")
        s.write(f"  prophage (tier4):       {n_proph}\n")
        s.write(f"top host phyla: {phyla.most_common(6)}\n")
        s.write(f"top host genera: {genera.most_common(10)}\n")
    print(open(a.summary).read())

if __name__ == "__main__":
    main()
