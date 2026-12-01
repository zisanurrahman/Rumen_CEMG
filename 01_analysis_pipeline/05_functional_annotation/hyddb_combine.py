#!/usr/bin/env python3
"""hyddb_combine.py - classify hydrogenase large subunits from HydDB/Greening HMMs.

Joins three signals per protein and writes one row per confident hydrogenase:
  * hmmsearch (combined HydDB class HMMs FeFe/NiFe/Fe) -> CLASS + bit score,
    gated by the per-class --domT cutoffs (FeFe 15.9 / NiFe 34.5 / Fe 54.4).
  * DIAMOND blastp vs HydDB_all_hydrogenases.faa -> SUBGROUP (from the hit header
    WP_xxx|Organism|[NiFe]_Group_1a) + pct_id, gated by the class id cutoffs
    ([NiFe] group 4 >50, other [NiFe] >30, [FeFe] >45, [Fe] >50) to cut FPs.
  * Bakta GFF3 -> contig/start/end for each protein (locus_tag namespace).

A protein is reported iff it passes BOTH the hmm class bit-score cutoff AND the
DIAMOND class id cutoff. stdlib only.
Output columns: protein_id, contig, start, end, class, subgroup, bitscore, pct_id
"""
import argparse, csv, sys, re

HMM_BIT = {"FeFe": 15.9, "NiFe": 34.5, "Fe": 54.4}

def norm_class(s):
    s = s.lower()
    if "fefe" in s: return "FeFe"
    if "nife" in s: return "NiFe"
    if s == "fe" or "[fe]" in s or "fe_only" in s or s.startswith("fe"): return "Fe"
    return None

def id_cutoff_ok(cls, subgroup, pid):
    if cls == "NiFe":
        # group 4 stricter; all other NiFe groups >30
        return pid > 50.0 if re.search(r"group[_ ]?4", subgroup, re.I) else pid > 30.0
    if cls == "FeFe": return pid > 45.0
    if cls == "Fe":   return pid > 50.0
    return False

def parse_domtbl(path):
    """best domain bit score per (protein, class) passing that class's cutoff."""
    best = {}  # protein -> (class, bitscore)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 14:
                continue
            protein = f[0]
            model = f[3]              # query name = FeFe / NiFe / Fe
            dom_score = float(f[13])  # domain bit score (matches --domT semantics)
            cls = norm_class(model)
            if cls is None or dom_score < HMM_BIT[cls]:
                continue
            if protein not in best or dom_score > best[protein][1]:
                best[protein] = (cls, dom_score)
    return best

def parse_diamond(path):
    """best hit per query: subgroup + pct_id (input already max-target-seqs 1)."""
    d = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            q, sseqid, pid = f[0], f[1], float(f[2])
            parts = sseqid.split("|")
            subgroup = parts[2] if len(parts) >= 3 else sseqid
            if q not in d or pid > d[q][1]:
                d[q] = (subgroup, pid)
    return d

def parse_gff(path):
    coords = {}
    if not path:
        return coords
    try:
        fh = open(path)
    except OSError:
        return coords
    with fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = f[8]
            keys = {}
            for kv in attrs.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    keys[k] = v
            for k in ("locus_tag", "ID"):
                if k in keys:
                    coords.setdefault(keys[k], (f[0], f[3], f[4]))
    return coords

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--domtbl", required=True)
    ap.add_argument("--diamond", required=True)
    ap.add_argument("--gff", default="")
    ap.add_argument("--gid", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    hmm = parse_domtbl(a.domtbl)
    dia = parse_diamond(a.diamond)
    gff = parse_gff(a.gff)

    hmm_pass = len(hmm)
    rows, dropped_id = [], 0
    for protein, (cls, bit) in sorted(hmm.items()):
        subgroup, pid = dia.get(protein, ("NA", 0.0))
        # require a DIAMOND hit passing the class id cutoff (FP filter)
        if subgroup == "NA" or not id_cutoff_ok(cls, subgroup, pid):
            dropped_id += 1
            continue
        contig, start, end = gff.get(protein, ("NA", "NA", "NA"))
        rows.append([protein, contig, start, end, cls, subgroup,
                     f"{bit:.1f}", f"{pid:.1f}"])

    with open(a.out, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["protein_id", "contig", "start", "end", "class",
                    "subgroup", "bitscore", "pct_id"])
        w.writerows(rows)

    sys.stderr.write(
        f"[hyddb] {a.gid}: hmm_pass={hmm_pass} confident={len(rows)} "
        f"dropped_by_id_cutoff={dropped_id}\n")

if __name__ == "__main__":
    main()
