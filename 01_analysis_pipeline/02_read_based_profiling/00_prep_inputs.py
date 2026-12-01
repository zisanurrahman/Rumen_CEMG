#!/usr/bin/env python3
# Build merged MetaPhlAn tables (species+genus; relab + estimated reads) and metadata for read-based analysis.
import os, glob, re, csv
P=os.path.expandvars("${PROJECT_DIR}")
MPA=f"{P}/results/read_based/taxonomy/metaphlan"
SHEET=f"{P}/metadata/read_based_samples.tsv"
OUT=f"{P}/results/read_based/analysis/inputs"; os.makedirs(OUT, exist_ok=True)

# --- sample list + metadata (authoritative order from sheet) ---
samples=[]; meta={}
with open(SHEET) as fh:
    for ln in fh:
        typ,sid,r1,r2=ln.rstrip("\n").split("\t")
        samples.append(sid)
        if typ=="CEMG":
            cow=sid.split("_")[0]; medium=re.sub(r'^C\d+_','',sid)
        else:
            cow=sid.replace("_RF",""); medium="RF"
        meta[sid]=dict(sample=sid,type=typ,cow=cow,medium=medium)
with open(f"{OUT}/metadata.tsv","w",newline="") as o:
    w=csv.writer(o,delimiter="\t"); w.writerow(["sample","type","cow","medium"])
    for s in samples: m=meta[s]; w.writerow([m["sample"],m["type"],m["cow"],m["medium"]])

# --- parse metaphlan profiles ---
# columns: clade_name, clade_taxid, relative_abundance, coverage, estimated_number_of_reads_from_the_clade
def level(clade):
    toks=clade.split("|"); last=toks[-1]
    if last.startswith("t__"): return "sgb"
    if last.startswith("s__"): return "species"
    if last.startswith("g__"): return "genus"
    return "other"
relab={"species":{}, "genus":{}}; reads={"species":{}, "genus":{}}
unclass={}  # sample -> unclassified relab
for s in samples:
    f=f"{MPA}/{s}/{s}_metaphlan.txt"
    if not os.path.exists(f):
        print("MISSING", f); continue
    with open(f) as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            p=ln.rstrip("\n").split("\t")
            if len(p)<5: continue
            clade=p[0]
            if clade=="UNCLASSIFIED":
                unclass[s]=float(p[2]); continue
            lv=level(clade)
            if lv not in ("species","genus"): continue
            feat=clade.split("|")[-1]  # terminal token, e.g. s__Prevotella_copri
            relab[lv].setdefault(feat,{})[s]=float(p[2])
            reads[lv].setdefault(feat,{})[s]=int(round(float(p[4]))) if p[4] not in ("","-") else 0

def write_matrix(d, path):
    feats=sorted(d.keys(), key=lambda k:-sum(d[k].values()))
    with open(path,"w",newline="") as o:
        w=csv.writer(o,delimiter="\t"); w.writerow(["feature"]+samples)
        for ft in feats:
            row=d[ft]; w.writerow([ft]+[("%.6g"%row[s] if s in row else "0") for s in samples])
    return len(feats)

ns=write_matrix(relab["species"], f"{OUT}/mpa_species_relab.tsv")
ng=write_matrix(relab["genus"],   f"{OUT}/mpa_genus_relab.tsv")
rs=write_matrix(reads["species"], f"{OUT}/mpa_species_reads.tsv")
rg=write_matrix(reads["genus"],   f"{OUT}/mpa_genus_reads.tsv")
with open(f"{OUT}/mpa_unclassified.tsv","w") as o:
    o.write("sample\tunclassified_relab\n")
    for s in samples: o.write(f"{s}\t{unclass.get(s,'NA')}\n")
print(f"samples={len(samples)} | species relab={ns} reads={rs} | genus relab={ng} reads={rg}")
print("wrote:", OUT)
