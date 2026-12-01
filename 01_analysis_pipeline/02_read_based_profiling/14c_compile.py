#!/usr/bin/env python3
# Compile per-sample merged taxid counts -> genus & species abundance matrices (CEMG vs RF) + summary.
import os, glob, collections
PROJ=os.path.expandvars("${PROJECT_DIR}")
M=f"{PROJ}/results/read_based/taxonomy/merged"
TAX=os.path.expandvars("${WORK_DIR}/kraken_build_stage/taxonomy")
parent={}; rank={}; name={}
for ln in open(f"{TAX}/nodes.dmp"):
    p=[x.strip() for x in ln.split("|")]; t=int(p[0]); parent[t]=int(p[1]); rank[t]=p[2]
for ln in open(f"{TAX}/names.dmp"):
    p=[x.strip() for x in ln.split("|")]
    if p[3]=="scientific name": name.setdefault(int(p[0]),p[1])
def ascend_to(t, want):  # nearest ancestor (incl self) of given rank
    seen=0
    while t and t in parent and seen<100:
        if rank.get(t)==want: return t
        if t==parent[t]: break
        t=parent[t]; seen+=1
    return None
gcache={}; scache={}
def genus_of(t):
    if t not in gcache: gcache[t]=ascend_to(t,"genus")
    return gcache[t]
def species_of(t):
    if t not in scache: scache[t]=ascend_to(t,"species")
    return scache[t]

samples=[]; gtab=collections.defaultdict(dict); stab=collections.defaultdict(dict); summ={}
for f in sorted(glob.glob(f"{M}/*.merged.taxcounts")):
    sid=os.path.basename(f).replace(".merged.taxcounts","")
    sf=f"{M}/{sid}.merged.summary"
    typ="?";
    if os.path.exists(sf):
        c=open(sf).read().split("\t"); typ=c[1] if len(c)>1 else "?"; summ[sid]=open(sf).read().strip()
    samples.append((sid,typ))
    gc=collections.Counter(); sc=collections.Counter()
    for ln in open(f):
        t,n=ln.split("\t"); t=int(t); n=int(n)
        g=genus_of(t);  gc[g]+= n if g else 0
        sp=species_of(t); sc[sp]+= n if sp else 0
    for g,v in gc.items():
        if g: gtab[g][sid]=v
    for s,v in sc.items():
        if s: stab[s][sid]=v
sids=[s for s,_ in samples]
def write_matrix(tab, path, label):
    rows=sorted(tab.keys(), key=lambda t:-sum(tab[t].values()))
    with open(path,"w") as o:
        o.write("taxid\t"+label+"\t"+"\t".join(sids)+"\n")
        for t in rows:
            o.write(f"{t}\t{name.get(t,'?')}\t"+"\t".join(str(tab[t].get(s,0)) for s in sids)+"\n")
    return len(rows)
ng=write_matrix(gtab, f"{M}/compiled_genus_matrix.tsv","genus")
nsp=write_matrix(stab, f"{M}/compiled_species_matrix.tsv","species")
with open(f"{M}/compiled_summary.tsv","w") as o:
    o.write("sample\ttype\ttotal_pairs\tclassified\tpct_classified\tfrom_custom\tfrom_pluspfp\n")
    for sid,_ in samples:
        if sid in summ: o.write(summ[sid]+"\n")
print(f"compiled: {len(sids)} samples, {ng} genera, {nsp} species -> {M}/compiled_{{genus,species}}_matrix.tsv + compiled_summary.tsv")
# quick CEMG-vs-RF mean %classified
import statistics as st
for ty in ("CEMG","RF"):
    vals=[float(summ[s].split("\t")[4]) for s,t in samples if t==ty and s in summ]
    if vals: print(f"  {ty}: n={len(vals)} mean %classified={st.mean(vals):.1f}")
