#!/usr/bin/env python3
"""Build MAG x CAZy-family counts and MAG x fibre-guild membership from DRAM annotations.

Family parsing: DRAM writes cazy_ids like 'GH5.hmm',
'GH5_4.hmm', 'GT2_Glycos_transf_2.hmm'. Families MUST be matched exactly after
parsing -- a substring test for 'GH5' would also swallow GH51/GH53/GH57.
"""
import os, re, sys, glob, csv
from collections import defaultdict

DRAM = os.path.expandvars("${PROJECT_DIR}/results/annotation/dram")
OUT  = os.path.expandvars("${PROJECT_DIR}/coauthor_rev_2026-08/results")

GUILDS = {
    "cellulolytic":     ["GH5","GH9","GH44","GH48","GH8","GH6","GH45"],
    "hemicellulolytic": ["GH10","GH11","GH43","GH51","GH54","GH67","GH115","GH120","GH26","GH53"],
    "pectinolytic":     ["GH28","PL1","PL9","PL10","PL11","PL12","CE8"],
    "amylolytic":       ["GH13","GH15","GH31","GH97","GH77","GH57"],
}
FAM_RE = re.compile(r'^([A-Z]{2,3}\d+)')

def parse_families(cell):
    """Return the set of exact CAZy families named in one DRAM cazy_ids cell."""
    fams = set()
    if not cell or cell in ("", "NA", "nan"):
        return fams
    for tok in re.split(r'[;,]\s*', cell):
        tok = tok.strip()
        if not tok:
            continue
        tok = re.sub(r'\.hmm$', '', tok)
        m = FAM_RE.match(tok)          # exact family prefix, subfamily suffix dropped
        if m:
            fams.add(m.group(1))
    return fams

def main():
    genomes = sorted(d for d in os.listdir(DRAM) if os.path.isdir(os.path.join(DRAM, d)))
    print(f"[cazy] {len(genomes)} DRAM genome dirs", file=sys.stderr)
    per_genome = {}
    all_fams = set()
    missing = []
    zero_cazy = []
    for g in genomes:
        ann = os.path.join(DRAM, g, "annotations.tsv")
        if not os.path.exists(ann):
            missing.append(g); continue
        counts = defaultdict(int)
        with open(ann, newline='') as fh:
            rd = csv.reader(fh, delimiter='\t')
            hdr = next(rd)
            try:
                ci = hdr.index("cazy_ids")
            except ValueError:
                # DRAM omits cazy_ids entirely when a genome has ZERO CAZy hits
                # (seen for C2_RF_83, C7_RF_94). That is a real zero, not a
                # missing annotation -- keep the genome with all-zero counts,
                # otherwise it silently drops out of every downstream join.
                per_genome[g] = counts
                zero_cazy.append(g)
                continue
            for row in rd:
                if len(row) <= ci:
                    continue
                for fam in parse_families(row[ci]):
                    counts[fam] += 1
        per_genome[g] = counts
        all_fams |= set(counts)
    if missing:
        print(f"[cazy] WARNING {len(missing)} genomes without annotations.tsv: {missing}", file=sys.stderr)
    if zero_cazy:
        print(f"[cazy] {len(zero_cazy)} genomes with ZERO CAZy hits (no cazy_ids column): {zero_cazy}", file=sys.stderr)

    all_fams = sorted(all_fams, key=lambda f: (f[:2], int(re.sub(r'\D','',f) or 0)))
    os.makedirs(OUT, exist_ok=True)

    with open(f"{OUT}/mag_cazy_family_counts.tsv", "w") as fh:
        fh.write("genome_id\t" + "\t".join(all_fams) + "\n")
        for g in sorted(per_genome):
            c = per_genome[g]
            fh.write(g + "\t" + "\t".join(str(c.get(f, 0)) for f in all_fams) + "\n")

    # Guild membership: a MAG belongs to a guild if it carries >=1 gene in >=1 family
    # of that guild. Also record the per-guild gene count and family breadth.
    with open(f"{OUT}/mag_fibre_guilds.tsv", "w") as fh:
        gnames = sorted(GUILDS)
        fh.write("genome_id\t" + "\t".join(
            [f"{g}_genes" for g in gnames] + [f"{g}_families" for g in gnames] +
            [f"is_{g}" for g in gnames]) + "\n")
        for g in sorted(per_genome):
            c = per_genome[g]
            genes = [sum(c.get(f, 0) for f in GUILDS[k]) for k in gnames]
            fams  = [sum(1 for f in GUILDS[k] if c.get(f, 0) > 0) for k in gnames]
            isg   = [1 if x > 0 else 0 for x in genes]
            fh.write(g + "\t" + "\t".join(str(x) for x in genes + fams + isg) + "\n")

    tot = {k: sum(1 for g in per_genome if any(per_genome[g].get(f,0)>0 for f in GUILDS[k])) for k in GUILDS}
    print(f"[cazy] families seen: {len(all_fams)}", file=sys.stderr)
    for k in sorted(tot):
        print(f"[cazy] guild {k}: {tot[k]} / {len(per_genome)} MAGs", file=sys.stderr)

main()
