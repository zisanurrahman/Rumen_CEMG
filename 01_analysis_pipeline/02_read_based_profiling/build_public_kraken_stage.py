#!/usr/bin/env python3
# Stage a public-only Kraken2 DB (RUG + MGnify + Anderson + Hungate1000; the 412 study MAGs and in-house isolate
# genomes excluded). Assigns each genome a custom species taxid (2e9+) under its best NCBI parent mapped from its
# GTDB lineage (Bracken-safe genus rollup).
# Emits: STAGE/library/added/public.fna, STAGE/seqid2taxid.map, STAGE/taxonomy/{nodes,names}.dmp
import sys, os, re, glob, gzip

NV=os.path.expandvars("${PROJECT_DIR}/results/catalog/novelty_v2")
CAT=os.path.expandvars("${PROJECT_DIR}/results/catalog")
TF=os.path.expandvars("${WORK_DIR}/taxfix")
NVREF=os.path.expandvars("${WORK_DIR}/novelty_refs")
NCBI_NODES=os.path.expandvars("${WORK_DIR}/kraken_build_stage/taxonomy/nodes.dmp")
NCBI_NAMES=os.path.expandvars("${WORK_DIR}/kraken_build_stage/taxonomy/names.dmp")
STAGE=sys.argv[1] if len(sys.argv)>1 else os.path.expandvars("${WORK_DIR}/kraken_public_stage")
CUSTOM_START=2000000000

os.makedirs(f"{STAGE}/library/added", exist_ok=True)
os.makedirs(f"{STAGE}/taxonomy", exist_ok=True)

PHYLUM_FIX={"Bacteroidota":"Bacteroidetes","Bacillota":"Firmicutes","Pseudomonadota":"Proteobacteria",
 "Actinomycetota":"Actinobacteria","Spirochaetota":"Spirochaetes","Fusobacteriota":"Fusobacteria",
 "Verrucomicrobiota":"Verrucomicrobia","Synergistota":"Synergistetes","Planctomycetota":"Planctomycetes",
 "Cyanobacteriota":"Cyanobacteria","Fibrobacterota":"Fibrobacteres","Elusimicrobiota":"Elusimicrobia"}

# ---- load NCBI taxonomy (filter OUT any old custom taxids >= 2e9 -> pure NCBI base) ----
print("loading NCBI taxonomy...", flush=True)
rank={}; ncbi_nodes_lines=[]
for line in open(NCBI_NODES):
    p=[x.strip() for x in line.split("|")]
    t=int(p[0])
    if t>=CUSTOM_START: continue        # drop old custom nodes
    rank[t]=p[2]; ncbi_nodes_lines.append(line)
WANT={"genus","family","order","class","phylum"}
byrank={r:{} for r in WANT}
ncbi_names_lines=[]
for line in open(NCBI_NAMES):
    p=[x.strip() for x in line.split("|")]
    t=int(p[0])
    if t>=CUSTOM_START: continue
    ncbi_names_lines.append(line)
    if p[3]=="scientific name":
        r=rank.get(t)
        if r in WANT: byrank[r].setdefault(p[1], t)
print(f"  NCBI nodes={len(ncbi_nodes_lines)} genus-names={len(byrank['genus'])}", flush=True)

strip=lambda g: re.sub(r'_[A-Z]+$','',g)
def parse(l):
    d={}
    for tok in l.split(";"):
        tok=tok.strip()
        if len(tok)>3 and tok[1:3]=="__": d[tok[0]]=tok[3:].strip()
    return d
def ncbi_parent(lin):
    d=parse(lin); dom=2157 if d.get("d")=="Archaea" else 2
    for rk,key in [("genus","g"),("family","f"),("order","o"),("class","c"),("phylum","p")]:
        nm=d.get(key,"")
        if not nm: continue
        nm=strip(nm)
        if rk=="phylum": nm=PHYLUM_FIX.get(nm,nm)
        if nm in byrank[rk]: return byrank[rk][nm], rk, d
    return dom, "domain", d

# ---- GTDB lineage sources per set ----
def load_map(path, kcol, vcol, sep="\t", skip_header=True):
    m={}
    if not os.path.exists(path): return m
    with open(path) as f:
        if skip_header: next(f,None)
        for line in f:
            c=line.rstrip("\n").split(sep)
            if len(c)>max(kcol,vcol): m[c[kcol]]=c[vcol]
    return m
rug_lin={}
for s in [f"{CAT}/gtdbtk_rug/gtdbtk.bac120.summary.tsv", f"{CAT}/gtdbtk_rug/gtdbtk.ar53.summary.tsv"]:
    rug_lin.update(load_map(s,0,1))
hun_lin={}
for s in [f"{CAT}/gtdbtk_hungate/gtdbtk.bac120.summary.tsv", f"{CAT}/gtdbtk_hungate/gtdbtk.ar53.summary.tsv"]:
    hun_lin.update(load_map(s,0,1))
and_lin={}
for s in [f"{TF}/and_bac.tsv", f"{TF}/and_ar.tsv"]:
    and_lin.update(load_map(s,0,1))
mg_lin=load_map(f"{NVREF}/genomes-all_metadata.tsv",0,14)   # Genome col1(idx0), Lineage col15(idx14)
print(f"lineage maps: rug={len(rug_lin)} hungate={len(hun_lin)} anderson={len(and_lin)} mgnify={len(mg_lin)}", flush=True)

# ---- per-set genome file lists + id->lineage resolver ----
def stem(path):
    b=os.path.basename(path)
    for ext in [".fasta.gz",".fna.gz",".fa.gz",".fasta",".fna",".fa"]:
        if b.endswith(ext): return b[:-len(ext)]
    return b
SETS=[
 ("hungate", f"{NV}/ref_hungate.txt", hun_lin, lambda s: s),
 ("anderson",f"{NV}/ref_anderson.txt", and_lin, lambda s: s),
 ("mgnify",  f"{NV}/ref_mgnify.txt",  mg_lin,  lambda s: s),
 ("rug",     f"{NV}/ref_rug.txt",     rug_lin, lambda s: s),
]

# ---- assign taxids + write library + seqid2taxid + registry ----
next_taxid=CUSTOM_START
custom_nodes=[]; custom_names=[]; reg=[]
s2t=open(f"{STAGE}/seqid2taxid.map","w")
libf=open(f"{STAGE}/library/added/public.fna","w")
setstats={}; rankstats={}
for setname, reflist, linmap, keyfn in SETS:
    n=0; miss=0
    for path in open(reflist):
        path=path.strip()
        if not path or not os.path.exists(path): continue
        gid=stem(path); lin=linmap.get(keyfn(gid))
        if lin is None or ";" not in lin:
            parent=2; rk="nolineage"; d={}
        else:
            parent, rk, d = ncbi_parent(lin)
        rankstats[rk]=rankstats.get(rk,0)+1
        taxid=next_taxid; next_taxid+=1
        sciname=(d.get("s") or d.get("g") or gid) if lin else gid
        if not sciname.strip(): sciname=gid
        custom_nodes.append(f"{taxid}\t|\t{parent}\t|\tspecies\t|\t\t|\t0\t|\t1\t|\t11\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\n")
        custom_names.append(f"{taxid}\t|\t{sciname} ({setname}:{gid})\t|\t\t|\tscientific name\t|\n")
        reg.append(f"{taxid}\t{sciname}\t{setname}\t{gid}\t{parent}\t{rk}\n")
        # stream contigs
        op=gzip.open(path,"rt") if path.endswith(".gz") else open(path)
        for line in op:
            if line.startswith(">"):
                cid=line[1:].split()[0]
                newid=f"kraken:taxid|{taxid}|{cid}"
                libf.write(f">{newid}\n")
                s2t.write(f"{newid}\t{taxid}\n")
            else:
                libf.write(line)
        op.close()
        n+=1
    setstats[setname]=n
    print(f"  {setname}: {n} genomes staged", flush=True)
s2t.close(); libf.close()

# ---- write combined taxonomy ----
with open(f"{STAGE}/taxonomy/nodes.dmp","w") as o:
    o.writelines(ncbi_nodes_lines); o.writelines(custom_nodes)
with open(f"{STAGE}/taxonomy/names.dmp","w") as o:
    o.writelines(ncbi_names_lines); o.writelines(custom_names)
with open(f"{STAGE}/public_taxid_registry.tsv","w") as o:
    o.write("taxid\tname\tset\tgenome\tparent_taxid\tresolved_rank\n"); o.writelines(reg)

tot=sum(setstats.values())
print(f"\n=== STAGED {tot} public genomes; custom taxids {CUSTOM_START}..{next_taxid-1} ===")
print("per set:", setstats)
print("parent resolution rank:", rankstats)
print(f"library: {STAGE}/library/added/public.fna | seqid2taxid + taxonomy written")
