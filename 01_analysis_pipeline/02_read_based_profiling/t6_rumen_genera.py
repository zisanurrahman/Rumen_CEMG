import os  # added: paths come from environment variables set by config.sh
#!/usr/bin/env python3
# "Rumen-associated genera" = the GTDB genera of the
# 10,879 genomes in kraken2_public_rumen. Same genome-to-lineage sources as r1_export_labels.py (RUG / Hungate GTDB-Tk,
# Anderson taxfix, MGnify metadata col 14); genus suffixes stripped (Butyrivibrio_A -> Butyrivibrio). read-only.
import sys, re, collections
OUT = sys.argv[1]
P = os.path.expandvars("${PROJECT_DIR}")
TF = os.path.expandvars("${WORK_DIR}/taxfix")
CAT = f"{P}/results/catalog"
NVREF = os.path.expandvars("${WORK_DIR}/novelty_refs")
DBP = os.path.expandvars("${DB_DIR}/kraken2_public_rumen")
def load_map(path, kcol, vcol):
    m = {}
    with open(path) as f:
        next(f)
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) > max(kcol, vcol): m[c[kcol]] = c[vcol]
    return m
def parse_lin(l):
    d = {}
    for tok in (l or "").split(";"):
        tok = tok.strip()
        if len(tok) > 3 and tok[1:3] == "__": d[tok[0]] = tok[3:].strip()
    return d
strip = lambda g: re.sub(r'_[A-Z]+$', '', g)
rug, hun, andl = {}, {}, {}
for s in [f"{CAT}/gtdbtk_rug/gtdbtk.bac120.summary.tsv", f"{CAT}/gtdbtk_rug/gtdbtk.ar53.summary.tsv"]: rug.update(load_map(s, 0, 1))
for s in [f"{CAT}/gtdbtk_hungate/gtdbtk.bac120.summary.tsv", f"{CAT}/gtdbtk_hungate/gtdbtk.ar53.summary.tsv"]: hun.update(load_map(s, 0, 1))
for s in [f"{TF}/and_bac.tsv", f"{TF}/and_ar.tsv"]: andl.update(load_map(s, 0, 1))
mg = load_map(f"{NVREF}/genomes-all_metadata.tsv", 0, 14)
LIN = {"rug": rug, "hungate": hun, "anderson": andl, "mgnify": mg}
rows = []; nset = collections.Counter(); nogen = collections.Counter()
with open(f"{DBP}/public_taxid_registry.tsv") as f:
    h = next(f).rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for ln in f:
        c = ln.rstrip("\n").split("\t"); s = c[ix["set"]]; g = c[ix["genome"]]
        d = parse_lin(LIN[s].get(g)); raw = d.get("g", "")
        nset[s] += 1
        if not raw: nogen[s] += 1
        rows.append((s, g, raw, strip(raw) if raw else "", d.get("p", ""), d.get("f", "")))
assert len(rows) == 10879, len(rows)
assert nset["rug"] == 4942, nset
with open(f"{OUT}/T6_public_rumen_genomes_gtdb_genus.tsv", "w") as o:
    o.write("set\tgenome\tgtdb_genus_raw\tgtdb_genus\tphylum\tfamily\n")
    for r in rows: o.write("\t".join(r) + "\n")
gen = collections.Counter(r[3] for r in rows if r[3])
with open(f"{OUT}/T6_rumen_associated_genera_gtdb.tsv", "w") as o:
    o.write("gtdb_genus\tn_genomes\n")
    for k, v in sorted(gen.items()): o.write(f"{k}\t{v}\n")
print("genomes per set", dict(nset)); print("genomes with no GTDB genus", dict(nogen))
print("distinct GTDB genera (suffix stripped)", len(gen), "raw", len({r[2] for r in rows if r[2]}))
print("DONE_OK")
