#!/usr/bin/env python3
# Exports per-sample taxon counts under two labellings:
#   public DB (kraken2_public_rumen, Fig 2/S1): published = kreport G / S rows (clade counts, keyed by taxid);
#     relabelled = direct counts; reads on a custom genome node take its GTDB genus (suffix stripped) / GTDB species
#     (or "unnamed:<genome>"); reads on NCBI nodes take their NCBI genus / species ancestor.
#   merged DB (kraken2_custom + PlusPFP, as 14c_compile.py): published = genus ancestor of each taxcount taxid in the
#     build-stage taxonomy (asserted equal to compiled_genus_matrix.tsv); relabelled = custom genome node -> GTDB genus
#     (suffix stripped), other taxids -> NCBI genus ancestor name.
# args: TMP (with build/ and public/ taxonomy dirs) OUTDIR
import sys, os, re, collections
TMP, OUT = sys.argv[1], sys.argv[2]
P = os.path.expandvars("${PROJECT_DIR}")
TB = f"{P}/results/read_based/taxonomy"
TF = os.path.expandvars("${WORK_DIR}/taxfix")
CAT = f"{P}/results/catalog"
NVREF = os.path.expandvars("${WORK_DIR}/novelty_refs")
DBP = os.path.expandvars("${DB_DIR}/kraken2_public_rumen")
SHEET = f"{P}/metadata/read_based_samples.tsv"
C0 = 2000000000
LOG = open(f"{OUT}/R1_export_SUMMARY.txt", "w")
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

samples = []
for ln in open(SHEET):
    c = ln.rstrip("\n").split("\t")
    if len(c) >= 2 and c[0] in ("CEMG", "RF"): samples.append((c[0], c[1]))
assert len(samples) == 107 and sum(t == "RF" for t, _ in samples) == 9
def medium(sid): return "RF" if sid.endswith("_RF") else sid.split("_", 1)[1]
def cow(sid): return sid.split("_", 1)[0]

# ---- custom DB (merged) ----
cpar, crk, cnm = load_tax(f"{TMP}/build/nodes.dmp", f"{TMP}/build/names.dmp")
iso_lin = {}
for s in [f"{TF}/iso_bac.tsv", f"{TF}/iso_ar.tsv", f"{TF}/and_bac.tsv", f"{TF}/and_ar.tsv"]: iso_lin.update(load_map(s, 0, 1))
cgen = {}
with open(f"{TF}/kraken2_custom/custom_taxid_registry.tsv") as f:
    h = next(f).rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        if not c[0].isdigit(): continue
        t = int(c[ix["taxid"]]); g = re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', c[ix["source_fasta"]])
        assert t in cpar
        cgen[t] = parse_lin(iso_lin.get(g)).get("g", "")
assert len(cgen) == 3860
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

# ---- public long table ----
pc = collections.Counter()
with open(f"{OUT}/R1_public_labels_long.tsv", "w") as o:
    o.write("sample\ttype\tcow\tmedium\tlevel\tversion\tlabel\tname\tcount\tclassified_pairs\n")
    for typ, sid in samples:
        rows = read_kreport(f"{TB}/public/{sid}.kreport")
        root = [cl for t, code, cl, d, p in rows if t == 1]; assert len(root) == 1
        G2 = collections.Counter(); S2 = collections.Counter()
        for t, code, cl, d, p in rows:
            if code == "G": o.write(f"{sid}\t{typ}\t{cow(sid)}\t{medium(sid)}\tgenus\tpublished\t{t}\t{pnm.get(t,'?')}\t{cl}\t{root[0]}\n"); pc["pubG"] += 1
            if code == "S": o.write(f"{sid}\t{typ}\t{cow(sid)}\t{medium(sid)}\tspecies\tpublished\t{t}\t{pnm.get(t,'?')}\t{cl}\t{root[0]}\n"); pc["pubS"] += 1
            if t == 0 or d == 0: continue
            if t in pinfo:
                r = pinfo[t]; gg = strip(r["gtdb_genus"]) if r["gtdb_genus"] else None
                if gg: G2[gg] += d
                S2[r["gtdb_species"] if r["gtdb_species"] else f"unnamed:{r['genome']}"] += d
            else:
                ga = anc_rank(t, "genus", ppar, prk)
                if ga: G2[pnm.get(ga)] += d
                sa = anc_rank(t, "species", ppar, prk)
                if sa: S2[pnm.get(sa)] += d
        for k, v in G2.items(): o.write(f"{sid}\t{typ}\t{cow(sid)}\t{medium(sid)}\tgenus\trelabelled\t{k}\t{k}\t{v}\t{root[0]}\n")
        for k, v in S2.items(): o.write(f"{sid}\t{typ}\t{cow(sid)}\t{medium(sid)}\tspecies\trelabelled\t{k}\t{k}\t{v}\t{root[0]}\n")
say("public long table rows:", dict(pc))

# ---- merged long table + reproduction assert ----
gcache = {}
def genus_of(t):
    if t not in gcache: gcache[t] = anc_rank(t, "genus", cpar, crk)
    return gcache[t]
pub = {}
with open(f"{OUT}/R1_merged_genus_long.tsv", "w") as o:
    o.write("sample\ttype\tcow\tmedium\tversion\tlabel\tname\tcount\tclassified_pairs\n")
    for typ, sid in samples:
        sm = open(f"{TB}/merged/{sid}.merged.summary").read().strip().split("\t"); assert sm[0] == sid; cl = int(sm[3])
        gp = collections.Counter(); gr = collections.Counter(); csum = 0
        for ln in open(f"{TB}/merged/{sid}.merged.taxcounts"):
            t, n = ln.split("\t"); t = int(t); n = int(n); csum += n
            g = genus_of(t)
            if g: gp[g] += n
            if t in cgen:
                if cgen[t]: gr[strip(cgen[t])] += n
            elif g: gr[cnm.get(g)] += n
        assert csum == cl
        pub[sid] = gp
        for k, v in gp.items(): o.write(f"{sid}\t{typ}\t{cow(sid)}\t{medium(sid)}\tpublished\t{k}\t{cnm.get(k,'?')}\t{v}\t{cl}\n")
        for k, v in gr.items(): o.write(f"{sid}\t{typ}\t{cow(sid)}\t{medium(sid)}\trelabelled\t{k}\t{k}\t{v}\t{cl}\n")
# assert published merged reproduces compiled_genus_matrix.tsv exactly
with open(f"{TB}/merged/compiled_genus_matrix.tsv") as f:
    h = next(f).rstrip("\n").split("\t"); assert h[0] == "taxid" and h[1] == "genus"
    cols = h[2:]; assert set(cols) == {s for _, s in samples}
    ncell = 0; nrow = 0
    for ln in f:
        c = ln.rstrip("\n").split("\t"); t = int(c[0]); nrow += 1
        for sid, v in zip(cols, c[2:]):
            assert pub[sid].get(t, 0) == int(v), (sid, t, v, pub[sid].get(t, 0)); ncell += 1
    for sid in cols: assert sum(1 for t, v in pub[sid].items() if v > 0) <= nrow
say(f"merged published genus counts reproduce compiled_genus_matrix.tsv: {nrow} genera x {len(cols)} samples, {ncell} cells, all equal")
say("DONE_OK")
