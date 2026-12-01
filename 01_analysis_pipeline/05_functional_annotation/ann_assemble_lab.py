#!/usr/bin/env python3
"""ann_assemble_lab.py - lab-side + final assembly (run by the lab driver after
hpc_annotation_DONE). Defensive per-tool parsing. Emits into RES/combined/:
  features_lab.tsv, features_long.tsv (hpc+lab merged),
  per_genome_summary.tsv, novel_MAG_functional_highlight.{tsv,md}
Reads pulled HPC tables from INPUTS/hpc_tables/ (features_hpc, pathway
matrix, manifest). Raw per-tool outputs remain the primary product."""
import os, csv, glob, re, sys, json
L = os.path.expandvars("${ANNOT_DIR}")
RES = f"{L}/results"; COMB = f"{RES}/combined"; NT = f"{L}/inputs/hpc_tables"
os.makedirs(COMB, exist_ok=True)
FCOLS = ["genome_id","origin","cow","novel_flag","target","tool","feature_type",
         "feature_id","contig","start","end","product","extra"]

# provenance from pulled manifest
prov, manifest = {}, {}
mpath = f"{NT}/genome_manifest.tsv"
if os.path.exists(mpath):
    with open(mpath) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            prov[r["genome_id"]] = (r.get("origin","NA"), r.get("cow","NA"), r.get("novel_flag","NA"))
            manifest[r["genome_id"]] = r
def P(g): return prov.get(g, ("NA","NA","NA"))
def genomes_in(sub):
    return sorted(os.path.basename(p) for p in glob.glob(f"{RES}/{sub}/*") if os.path.isdir(p))

lab_rows = []
def add(g,tool,ft,fid,contig,start,end,product,extra=""):
    o,c,n = P(g); lab_rows.append([g,o,c,n,"rep",tool,ft,fid,contig,start,end,product,extra])

# dbCAN: overview.tsv, keep >=2-tool CAZymes
for g in genomes_in("dbcan"):
    ov = f"{RES}/dbcan/{g}/overview.tsv"
    if not os.path.exists(ov): continue
    try:
        with open(ov) as fh:
            rdr=csv.reader(fh,delimiter="\t"); hdr=next(rdr)
            for r in rdr:
                if len(r)<5: continue
                calls=[x for x in r[1:5] if x and x not in ("N","-","")]
                # count tool columns (last 3 of the typical 5) that are non-N
                ntool=sum(1 for x in r[2:5] if x and x not in ("N","-",""))
                if ntool>=2:
                    add(g,"dbcan","CAZyme",r[0],"","","",";".join(calls))
    except Exception as e: print(f"WARN dbcan {g}: {e}",file=sys.stderr)

# gutSMASH: region gbks -> MGC
for g in genomes_in("gutsmash"):
    for gbk in sorted(glob.glob(f"{RES}/gutsmash/{g}/**/*.region*.gbk",recursive=True)):
        try:
            prods=[];
            with open(gbk) as fh:
                for line in fh:
                    m=re.search(r'/product="([^"]+)"',line);
                    if m: prods.append(m.group(1))
            rid=re.search(r'(region\d+)',os.path.basename(gbk))
            add(g,"gutsmash","MGC",rid.group(1) if rid else os.path.basename(gbk),"","","",";".join(sorted(set(prods))) or "unknown")
        except Exception as e: print(f"WARN gutsmash {g}: {e}",file=sys.stderr)

# macrel: <gid>_filtered.tsv (prob>=0.5)
for g in genomes_in("macrel"):
    ft=f"{RES}/macrel/{g}/{g}_filtered.tsv"
    src=ft if os.path.exists(ft) else None
    try:
        if src:
            with open(src) as fh:
                rdr=csv.reader(fh,delimiter="\t")
                for i,r in enumerate(rdr):
                    if i==0 or len(r)<3: continue
                    add(g,"macrel","AMP",r[0],"","","",r[2] if len(r)>2 else "", f'{{"prob":"{r[2]}"}}' if len(r)>2 else "")
    except Exception as e: print(f"WARN macrel {g}: {e}",file=sys.stderr)

# RGI: <gid>_rgi_filtered.tsv
for g in genomes_in("rgi"):
    ft=f"{RES}/rgi/{g}/{g}_rgi_filtered.tsv"
    if not os.path.exists(ft): continue
    try:
        with open(ft) as fh:
            rdr=csv.DictReader(fh,delimiter="\t")
            for r in rdr:
                aro=r.get("Best_Hit_ARO",""); fam=r.get("AMR Gene Family","")
                add(g,"rgi","ARG",aro,r.get("Contig",""),r.get("Start",""),r.get("Stop",""),fam,
                    f'{{"cutoff":"{r.get("Cut_Off","")}"}}')
    except Exception as e: print(f"WARN rgi {g}: {e}",file=sys.stderr)

# AMRFinderPlus
for f in glob.glob(f"{RES}/amrfinder/*_amrfinder.tsv"):
    g=os.path.basename(f)[:-len("_amrfinder.tsv")]
    try:
        with open(f) as fh:
            rdr=csv.DictReader(fh,delimiter="\t")
            for r in rdr:
                sym=r.get("Gene symbol") or r.get("Element symbol") or ""
                etype=r.get("Element type","")
                add(g,"amrfinder",etype or "AMR",sym,r.get("Contig id",""),r.get("Start",""),r.get("Stop",""),
                    r.get("Sequence name",""), f'{{"subtype":"{r.get("Element subtype","")}"}}')
    except Exception as e: print(f"WARN amrfinder {g}: {e}",file=sys.stderr)

# VFDB diamond -f6
for f in glob.glob(f"{RES}/vfdb/*_vfdb.tsv"):
    g=os.path.basename(f)[:-len("_vfdb.tsv")]
    try:
        with open(f) as fh:
            for line in fh:
                r=line.rstrip("\n").split("\t")
                if len(r)<8: continue
                add(g,"vfdb","VF",r[1],"","","",r[7],f'{{"pident":"{r[2]}","qcov":"{r[4]}"}}')
    except Exception as e: print(f"WARN vfdb {g}: {e}",file=sys.stderr)

# BiG-SCAPE GCF assignments (best-effort: find a clustering tsv mapping BGC->GCF)
gcf_of = {}
for tsv in glob.glob(f"{RES}/bigscape/**/*clustering*.tsv",recursive=True)+glob.glob(f"{RES}/bigscape/**/*.tsv",recursive=True):
    try:
        with open(tsv) as fh:
            rdr=csv.reader(fh,delimiter="\t"); hdr=[h.lower() for h in next(rdr)]
            bi=next((i for i,h in enumerate(hdr) if "record" in h or "bgc" in h or "name" in h),0)
            gi=next((i for i,h in enumerate(hdr) if "family" in h or "gcf" in h),None)
            if gi is None: continue
            for r in rdr:
                if len(r)>max(bi,gi): gcf_of[r[bi]]=r[gi]
        break
    except Exception as e: print(f"WARN bigscape {tsv}: {e}",file=sys.stderr)

with open(f"{COMB}/features_lab.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(FCOLS); w.writerows(lab_rows)
print(f"features_lab: {len(lab_rows)} rows")

# ---- merge hpc + lab -> features_long ----
long_rows=list(lab_rows); nf=f"{NT}/features_hpc.tsv"
if os.path.exists(nf):
    with open(nf) as fh:
        rdr=csv.reader(fh,delimiter="\t"); next(rdr,None)
        for r in rdr:
            if len(r)>=len(FCOLS): long_rows.append(r[:len(FCOLS)])
with open(f"{COMB}/features_long.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(FCOLS); w.writerows(long_rows)
print(f"features_long: {len(long_rows)} rows")

# ---- per-genome summary ----
allg = sorted(manifest) if manifest else sorted({r[0] for r in long_rows})
by_tool_type = {}
for r in long_rows:
    by_tool_type.setdefault(r[0],{}).setdefault(r[6],0); by_tool_type[r[0]][r[6]]+=1
# pathway matrix -> count "complete" (>=0.8) per genome
pw_complete={}
pm=f"{NT}/pathway_completeness_matrix.tsv"
if os.path.exists(pm):
    with open(pm) as fh:
        rdr=csv.reader(fh,delimiter="\t"); hdr=next(rdr)
        for r in rdr:
            c=0
            for v in r[1:]:
                try:
                    if float(v)>=0.8: c+=1
                except Exception: pass
            pw_complete[r[0]]=c
SCOLS=["genome_id","origin","cow","novel_flag","mimag_tier","gtdb_taxonomy",
       "n_bgc","n_cazyme","n_arg_rgi","n_amr_amrfinder","n_vf","n_amp","n_mgc",
       "n_rrna_trna_features","n_pathways_complete_ge80"]
with open(f"{COMB}/per_genome_summary.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(SCOLS)
    for g in allg:
        t=by_tool_type.get(g,{}); m=manifest.get(g,{})
        w.writerow([g,*(P(g)[:2]),P(g)[2], m.get("mimag_tier","NA"), m.get("gtdb_taxonomy","NA"),
                    t.get("BGC",0), t.get("CAZyme",0), t.get("ARG",0),
                    sum(v for k,v in t.items() if k not in ("BGC","CAZyme","ARG","VF","AMP","MGC","tRNA","rRNA","ncRNA","crispr") ) if False else t.get("AMR",0)+t.get("plus",0),
                    t.get("VF",0), t.get("AMP",0), t.get("MGC",0),
                    t.get("tRNA",0)+t.get("rRNA",0)+t.get("crispr",0),
                    pw_complete.get(g,"NA")])
print("per_genome_summary written")

# ---- novel-MAG functional highlight (240 novel reps) ----
def isnovel(g): return manifest.get(g,{}).get("novel_flag")=="Y"
nov=[g for g in allg if isnovel(g)]; kno=[g for g in allg if manifest.get(g,{}).get("novel_flag")=="N"]
def mean(gs,key):
    vals=[by_tool_type.get(g,{}).get(key,0) for g in gs]; return round(sum(vals)/len(vals),2) if gs else 0
with open(f"{COMB}/novel_MAG_functional_highlight.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t")
    w.writerow(["genome_id","cow","gtdb_taxonomy","n_bgc","n_cazyme","n_arg","n_vf","n_amp","n_mgc","n_pathways_complete_ge80"])
    for g in nov:
        t=by_tool_type.get(g,{}); m=manifest.get(g,{})
        w.writerow([g,P(g)[1],m.get("gtdb_taxonomy","NA"),t.get("BGC",0),t.get("CAZyme",0),
                    t.get("ARG",0),t.get("VF",0),t.get("AMP",0),t.get("MGC",0),pw_complete.get(g,"NA")])
with open(f"{COMB}/novel_MAG_functional_highlight.md","w") as fh:
    fh.write("# Novel-MAG functional highlight (Rumen CEMG)\n\n")
    fh.write(f"- Novel reps (novel vs Hungate/Anderson/MGnify): **{len(nov)}** of {len(allg)}\n")
    fh.write(f"- Known reps: {len(kno)}\n\n")
    fh.write("## Mean functional feature counts: novel vs known\n\n")
    fh.write("| class | novel mean | known mean |\n|---|---|---|\n")
    for lab,key in [("BGCs (antiSMASH)","BGC"),("CAZymes (dbCAN >=2 tools)","CAZyme"),
                    ("ARGs (RGI)","ARG"),("Virulence (VFDB)","VF"),("AMPs (macrel)","AMP"),("MGCs (gutSMASH)","MGC")]:
        fh.write(f"| {lab} | {mean(nov,key)} | {mean(kno,key)} |\n")
    npw=[pw_complete.get(g,0) for g in nov if isinstance(pw_complete.get(g),int)]
    if npw: fh.write(f"\n- Mean complete pathways/modules (>=80%) in novel reps: {round(sum(npw)/len(npw),1)}\n")
    fh.write("\n_Provenance + novel_flag are on every features_long row. gutSMASH is gut-curated — treat MGCs with the rumen caveat. VFDB id>=80 (not 90). MIMAG tier confirmation uses Bakta rRNA/tRNA._\n")
print(f"novel highlight written ({len(nov)} novel reps)")
