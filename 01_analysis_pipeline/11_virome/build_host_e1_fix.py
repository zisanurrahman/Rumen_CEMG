#!/usr/bin/env python3
"""Merge host-prediction tiers -> cemg_votu_host_final.tsv. Tier priority CRISPR > iPHoP > prophage.

Host attribution from CRISPR spacer / prophage source genome id (<gid>__...) mapped to GTDB lineage;
'unbinned__' sources have no MAG lineage. Optional iPHoP genus CSV folded in for vOTUs without CRISPR.

Host identity: majority vote on the number of DISTINCT supporting spacers, tie-broken by best bitscore,
then by genome id for determinism. Support counts and the runner-up are written to an ambiguity report.
iPHoP host_phylum is taken from the `p__` rank; where iPHoP emits several rows for one virus the
highest-confidence row wins.

Input BLAST tables must carry the 15-column `gaps`-aware outfmt written by e1_crispr_prophage.sh:
  1 qseqid 2 sseqid 3 pident 4 length 5 mismatch 6 gapopen 7 gaps 8 qlen 9 slen
 10 qstart 11 qend 12 sstart 13 send 14 evalue 15 bitscore
"""
import argparse, csv
from collections import Counter, defaultdict

N_BLAST_COLS = 15
I_BITSCORE = 14


def gid_of(query):
    """spacer/prophage query header is '<genome>__<contig>...' -> genome"""
    return query.split("__", 1)[0] if "__" in query else query


def load_gtdb(path):
    lut = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}

        def get(f, col):
            i = idx.get(col, -1)
            return f[i] if 0 <= i < len(f) else ""

        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0]:
                continue
            g = f[idx["genome"]] if "genome" in idx else f[0]
            lut[g] = {"phylum": get(f, "phylum"),
                      "genus": get(f, "genus"),
                      "species": get(f, "species")}
    return lut


def lineage(gid, gtdb):
    if gid.startswith("unbinned"):
        return ("", "", "unbinned_contig")
    d = gtdb.get(gid)
    if not d:
        return ("", "", gid)
    return (d["phylum"], d["genus"], d["species"])


def collapse_blast(path, label, prefer_binned=False):
    """vOTU -> (winning_gid, n_distinct_spacers, best_bitscore, ambiguity_record)

    Majority vote over distinct supporting queries, tie-break on bitscore then gid.

    prefer_binned: an `unbinned__` source is an unassignable contig fragment, not a competing
    host *taxon* - it frequently belongs to the very MAG it outvotes, and it carries no lineage.
    With this flag a lineage-bearing MAG wins whenever one supports the vOTU at all, and the
    evidence ranking is applied WITHIN that group. Without it, raw spacer counts decide and
    ~1 in 8 direct links migrates from a named genus to `unbinned` (measured on this catalogue).
    """
    # votu -> gid -> {"queries": set(), "best": float}
    ev = defaultdict(lambda: defaultdict(lambda: {"queries": set(), "best": float("-inf")}))
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < N_BLAST_COLS:
            raise SystemExit(
                f"FATAL {label}: expected {N_BLAST_COLS} BLAST columns (gaps-aware outfmt), "
                f"got {len(f)} in {path}. Re-run e1_crispr_prophage.sh with the fixed -outfmt.")
        votu, gid = f[1], gid_of(f[0])
        try:
            bits = float(f[I_BITSCORE])
        except ValueError:
            raise SystemExit(f"FATAL {label}: non-numeric bitscore {f[I_BITSCORE]!r} in {path}")
        rec = ev[votu][gid]
        rec["queries"].add(f[0])
        rec["best"] = max(rec["best"], bits)

    out, ambig = {}, []
    for votu, cands in ev.items():
        pool = cands
        if prefer_binned:
            binned = {g: v for g, v in cands.items() if not g.startswith("unbinned")}
            if binned:
                pool = binned
        ranked = sorted(pool.items(),
                        key=lambda kv: (-len(kv[1]["queries"]), -kv[1]["best"], kv[0]))
        gid, rec = ranked[0]
        out[votu] = (gid, len(rec["queries"]), rec["best"])
        if len(ranked) > 1:
            r2gid, r2 = ranked[1]
            ambig.append((votu, label, len(cands), gid, len(rec["queries"]), f"{rec['best']:.1f}",
                          r2gid, len(r2["queries"]), f"{r2['best']:.1f}"))
    return out, ambig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spacer", required=True)
    ap.add_argument("--prophage", required=True)
    ap.add_argument("--gtdb", required=True)
    ap.add_argument("--iphop", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--ambiguity", default=None)
    ap.add_argument("--prefer-binned", action="store_true",
                    help="when both a lineage-bearing MAG and an unbinned contig support a vOTU, "
                         "keep the MAG (see collapse_blast docstring)")
    a = ap.parse_args()

    gtdb = load_gtdb(a.gtdb)
    host = {}
    ambiguity = []

    def put(votu, tier, method, gid, ph, ge, sp, score, support):
        if votu in host:
            return False
        host[votu] = {"tier": tier, "method": method, "host_gid": gid, "phylum": ph,
                      "genus": ge, "species": sp, "score": score, "support": support}
        return True

    # ---- tier 1: CRISPR spacers (strain-level) ----
    crispr, amb = collapse_blast(a.spacer, "CRISPR", a.prefer_binned)
    ambiguity += amb
    for votu, (gid, nsup, _bits) in crispr.items():
        ph, ge, sp = lineage(gid, gtdb)
        put(votu, 1, "CRISPR", gid, ph, ge, sp, "NA", nsup)

    # ---- tier 2: iPHoP genus ----
    n_iphop = 0
    if a.iphop:
        try:
            best = {}   # votu -> (score, lineage_string)
            with open(a.iphop) as fh:
                r = csv.reader(fh)
                next(r, None)
                for row in r:
                    if len(row) < 3:
                        continue
                    votu = row[0].strip()
                    lin = row[2].strip()
                    try:
                        sc = float(row[3]) if len(row) > 3 and row[3].strip() else -1.0
                    except ValueError:
                        sc = -1.0
                    # keep the highest-confidence row per virus, deterministically
                    if votu not in best or (sc, lin) > (best[votu][0], best[votu][1]):
                        best[votu] = (sc, lin)
            for votu, (sc, lin) in best.items():
                ranks = [x for x in lin.split(";") if x]
                ph = next((x for x in ranks if x.startswith("p__")), "")
                ge = next((x for x in ranks if x.startswith("g__")), ranks[-1] if ranks else "")
                score = f"{sc:.2f}" if sc >= 0 else "NA"
                if put(votu, 2, "iPHoP", "IMG_VR", ph, ge, "", score, 1):
                    n_iphop += 1
        except FileNotFoundError:
            pass

    # ---- tier 4: prophage blastn ----
    proph, amb = collapse_blast(a.prophage, "prophage", a.prefer_binned)
    ambiguity += amb
    for votu, (gid, nsup, _bits) in proph.items():
        ph, ge, sp = lineage(gid, gtdb)
        put(votu, 4, "prophage", gid, ph, ge, sp, "NA", nsup)

    with open(a.out, "w") as o:
        o.write("vOTU\ttier\tmethod\thost_gid\thost_phylum\thost_genus\thost_species\tscore\tn_support\n")
        for votu, d in sorted(host.items()):
            o.write(f"{votu}\t{d['tier']}\t{d['method']}\t{d['host_gid']}\t{d['phylum']}\t"
                    f"{d['genus']}\t{d['species']}\t{d['score']}\t{d['support']}\n")

    if a.ambiguity:
        with open(a.ambiguity, "w") as o:
            o.write("vOTU\ttier\tn_candidate_hosts\twinner_gid\twinner_spacers\twinner_bits\t"
                    "runnerup_gid\trunnerup_spacers\trunnerup_bits\n")
            for row in sorted(ambiguity):
                o.write("\t".join(str(x) for x in row) + "\n")

    n_crispr = sum(1 for d in host.values() if d["method"] == "CRISPR")
    n_proph = sum(1 for d in host.values() if d["method"] == "prophage")
    genera = Counter(d["genus"] for d in host.values() if d["genus"])
    phyla = Counter(d["phylum"] for d in host.values() if d["phylum"])
    dgen = Counter(d["genus"] for d in host.values()
                   if d["genus"] and d["method"] in ("CRISPR", "prophage"))
    with open(a.summary, "w") as s:
        s.write("STAGE E — host prediction (CEMG-scoped refs, NO RGI) [2026-08 audit-fixed]\n")
        s.write(f"vOTUs with a host call: {len(host)}\n")
        s.write(f"  CRISPR (tier1, strain): {n_crispr}\n")
        s.write(f"  iPHoP (tier2, genus):   {n_iphop}\n")
        s.write(f"  prophage (tier4):       {n_proph}\n")
        s.write(f"  DIRECT (CRISPR+prophage): {n_crispr + n_proph}\n")
        s.write(f"contested host calls (>1 candidate genome): {len(ambiguity)}\n")
        s.write(f"top host phyla: {phyla.most_common(8)}\n")
        s.write(f"top host genera: {genera.most_common(12)}\n")
        s.write(f"top DIRECT-link host genera: {dgen.most_common(20)}\n")
    print(open(a.summary).read())


if __name__ == "__main__":
    main()
