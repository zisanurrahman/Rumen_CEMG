import os  # added: paths come from environment variables set by config.sh
#!/usr/bin/env python3
"""V15 P1b (copy of revision_2026-10-21/scripts/t10_p1_relabel.py; cows extended to all five, removed kreports of C5/C6/C7 from the v15 rerun, C8/C9 from October). Original docstring: CEMG revision 2026-10-21, T10 P1 step 2: GTDB-relabelled genus counts of the plant-removed RF read pairs (C5, C8, C9),
classified with kraken2_public_rumen. Relabelling code copied verbatim from r1_export_labels.py (public DB part).
Also relabels the published RF kreports of the same cows and asserts they equal R1_public_labels_long (RF, relabelled).
args: TMP (with public/ taxonomy) OUTDIR(tables)"""
import sys, re, collections, gzip
TMP, OUT = sys.argv[1], sys.argv[2]
P = os.path.expandvars("${PROJECT_DIR}")
TB = f"{P}/results/read_based/taxonomy"
TF = os.path.expandvars("${WORK_DIR}/taxfix")
CAT = f"{P}/results/catalog"
NVREF = os.path.expandvars("${WORK_DIR}/novelty_refs")
DBP = os.path.expandvars("${DB_DIR}/kraken2_public_rumen")
RV10 = f"{P}/revision_2026-10-21/tables"
KREP = {"C5": OUT, "C6": OUT, "C7": OUT, "C8": RV10, "C9": RV10}
LOG = open(f"{OUT}/P1_relabel_SUMMARY.txt", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()

def load_tax(nodes, names):
    par, rk, nm = {}, {}, {}
    for ln in open(nodes):
        p = [x.strip() for x in ln.split("|")]
        t = int(p[0]); par[t] = int(p[1]); rk[t] = p[2]
    for ln in open(names):
        p = [x.strip() for x in ln.split("|")]
        if p[3] == "scientific name": nm.setdefault(int(p[0]), p[1])
    return par, rk, nm
def anc_rank(t, want, par, rk):
    n = 0
    while t in par and n < 200:
        if rk.get(t) == want: return t
        if par[t] == t: break
        t = par[t]; n += 1
    return None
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
# ---- public DB ----
ppar, prk, pnm = load_tax(f"{TMP}/public/nodes.dmp", f"{TMP}/public/names.dmp")
rug, hun, andl = {}, {}, {}
for s in [f"{CAT}/gtdbtk_rug/gtdbtk.bac120.summary.tsv", f"{CAT}/gtdbtk_rug/gtdbtk.ar53.summary.tsv"]: rug.update(load_map(s, 0, 1))
for s in [f"{CAT}/gtdbtk_hungate/gtdbtk.bac120.summary.tsv", f"{CAT}/gtdbtk_hungate/gtdbtk.ar53.summary.tsv"]: hun.update(load_map(s, 0, 1))
for s in [f"{TF}/and_bac.tsv", f"{TF}/and_ar.tsv"]: andl.update(load_map(s, 0, 1))
mg = load_map(f"{NVREF}/genomes-all_metadata.tsv", 0, 14)
LIN = {"rug": rug, "hungate": hun, "anderson": andl, "mgnify": mg}
pinfo = {}
with open(f"{DBP}/public_taxid_registry.tsv") as f:
    h = next(f).rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        t = int(c[ix["taxid"]]); s = c[ix["set"]]; g = c[ix["genome"]]
        assert t in ppar and ppar[t] == int(c[ix["parent_taxid"]])
        d = parse_lin(LIN[s].get(g))
        pinfo[t] = dict(genome=g, gtdb_genus=d.get("g", ""), gtdb_species=d.get("s", ""))
assert len(pinfo) == 10879

def read_kreport(path):
    rows = []; stack = []
    for ln in open(path):
        c = ln.rstrip("\n").split("\t")
        if len(c) < 6: continue
        clade = int(c[1]); direct = int(c[2]); code = c[3]; t = int(c[4]); raw = c[5]
        depth = (len(raw) - len(raw.lstrip(" "))) // 2
        if t == 0: rows.append((t, code, clade, direct, None)); continue
        while stack and stack[-1][0] >= depth: stack.pop()
        p = stack[-1][1] if stack else None
        stack.append((depth, t)); rows.append((t, code, clade, direct, p))
    return rows

def read_kreport(path):
    rows = []; stack = []
    for ln in open(path):
        c = ln.rstrip("\n").split("\t")
        if len(c) < 6: continue
        clade = int(c[1]); direct = int(c[2]); code = c[3]; t = int(c[4]); raw = c[5]
        depth = (len(raw) - len(raw.lstrip(" "))) // 2
        if t == 0: rows.append((t, code, clade, direct, None)); continue
        while stack and stack[-1][0] >= depth: stack.pop()
        p = stack[-1][1] if stack else None
        stack.append((depth, t)); rows.append((t, code, clade, direct, p))
    return rows

def relabel_genus(path):
    rows = read_kreport(path)
    root = [cl for t, code, cl, d, p in rows if t == 1]; assert len(root) == 1
    G2 = collections.Counter()
    for t, code, cl, d, p in rows:
        if t == 0 or d == 0: continue
        if t in pinfo:
            r = pinfo[t]; gg = strip(r["gtdb_genus"]) if r["gtdb_genus"] else None
            if gg: G2[gg] += d
        else:
            ga = anc_rank(t, "genus", ppar, prk)
            if ga: G2[pnm.get(ga)] += d
    return G2, root[0]

r1 = collections.defaultdict(dict)
with gzip.open(f"{RV10}/R1_public_labels_long.tsv.gz", "rt") as f:
    h = next(f).rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        if c[ix["type"]] == "RF" and c[ix["level"]] == "genus" and c[ix["version"]] == "relabelled":
            r1[c[ix["cow"]]][c[ix["name"]]] = int(c[ix["count"]])
with open(f"{OUT}/P1_genus_relabelled_removed_vs_retained.tsv", "w") as o:
    o.write("cow\tgenus\tremoved_pairs\tretained_pairs_published\tremoved_root\tretained_root\n")
    for cow in ("C5", "C6", "C7", "C8", "C9"):
        pubG, pubroot = relabel_genus(f"{TB}/public/{cow}_RF.kreport")
        assert dict(pubG) == r1[cow], f"{cow}: published RF relabel != R1"
        remG, remroot = relabel_genus(f"{KREP[cow]}/T10_P1_{cow}_plantremoved_public.kreport")
        for g in sorted(set(pubG) | set(remG)):
            o.write(f"{cow}\t{g}\t{remG.get(g,0)}\t{pubG.get(g,0)}\t{remroot}\t{pubroot}\n")
        say(cow, "ASSERT published RF relabelled genus counts == R1 (", len(pubG), "genera ); removed genera", len(remG))
say("ALL_DONE")
