#!/usr/bin/env python3
"""aggregate_hyddb.py - per-genome hydrogenase classes from the HydDB per-protein table (hyddb_combine.py).
stdlib only."""
import os, csv, glob, re, sys
PROJ=os.path.expandvars("${PROJECT_DIR}")
ANN=f"{PROJ}/results/annotation"; OH=f"{ANN}/hydrogenases"
OUT=f"{ANN}/combined"; os.makedirs(OUT, exist_ok=True)

# manifest -> gtdb + origin
man={}
with open(f"{ANN}/manifest/genome_manifest.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        man[r["genome_id"]]=r
def tax(g): return man.get(g,{}).get("gtdb_taxonomy","NA")
def genus(g):
    t=tax(g); m=re.search(r"g__([^;]+)", t); return m.group(1) if m else "NA"

def grp(subgroup):
    m=re.search(r"Group[_ ]?(\d)", subgroup)
    return m.group(1) if m else None

CLASSES=["FeFe","NiFe_grp1_uptake","NiFe_grp2","NiFe_grp3","NiFe_grp4_Ech","Fe_Hmd"]
rows=[]; carry={c:0 for c in CLASSES}; n_any=n_prod=n_upt=0
genus_classes={}
allg=sorted(man)
for g in allg:
    f=f"{OH}/{g}.hyd.tsv"
    cnt={c:0 for c in CLASSES}
    if os.path.exists(f):
        with open(f) as fh:
            rdr=csv.DictReader(fh, delimiter="\t")
            for r in rdr:
                cls=r["class"]; sg=r["subgroup"]; gr=grp(sg)
                if cls=="FeFe": cnt["FeFe"]+=1
                elif cls=="Fe": cnt["Fe_Hmd"]+=1
                elif cls=="NiFe":
                    if gr=="1": cnt["NiFe_grp1_uptake"]+=1
                    elif gr=="2": cnt["NiFe_grp2"]+=1
                    elif gr=="3": cnt["NiFe_grp3"]+=1
                    elif gr=="4": cnt["NiFe_grp4_Ech"]+=1
                    else: cnt["NiFe_grp1_uptake"]+=1  # unresolved NiFe -> default uptake-ish
    prod = 1 if (cnt["FeFe"]>0 or cnt["NiFe_grp4_Ech"]>0) else 0
    upt  = 1 if (cnt["NiFe_grp1_uptake"]>0) else 0
    anyh = 1 if sum(cnt.values())>0 else 0
    n_any+=anyh; n_prod+=prod; n_upt+=upt
    for c in CLASSES:
        if cnt[c]>0: carry[c]+=1
    if anyh:
        gn=genus(g); genus_classes.setdefault(gn,{c:0 for c in CLASSES})
        for c in CLASSES:
            genus_classes[gn][c]+=cnt[c]
    rows.append([g, tax(g)]+[cnt[c] for c in CLASSES]+[prod,upt])

hdr=["genome_id","gtdb_taxonomy"]+CLASSES+["H2_producing","H2_uptake"]
with open(f"{OUT}/hydrogenase_class_per_genome_HydDB.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(hdr); w.writerows(rows)

print("=== HydDB hydrogenase classification (412 CEMG reps) ===")
print(f"genomes with any hydrogenase : {n_any}   (METABOLIC-HMM table: ~162)")
print(f"H2-producing (FeFe or grp4)  : {n_prod}   (METABOLIC-HMM: 148)")
print(f"H2-uptake  (NiFe grp1)       : {n_upt}   (METABOLIC-HMM: 35)")
print("genomes carrying each class:")
old={"FeFe":117,"NiFe_grp1_uptake":35,"NiFe_grp2":2,"NiFe_grp3":0,"NiFe_grp4_Ech":38,"Fe_Hmd":0}
for c in CLASSES:
    print(f"  {c:18s}: {carry[c]:4d}   (METABOLIC-HMM: {old[c]})")
print("\ngenus spot-checks (HydDB; class totals across genomes of that genus):")
for gn in ["Butyrivibrio","Pseudobutyrivibrio","Selenomonas","Selenomonas_A","Selenomonas_C",
           "Veillonella","Schwartzia","Desulfovibrio"]:
    d=genus_classes.get(gn)
    if d: print(f"  {gn:18s}: "+", ".join(f"{c}={d[c]}" for c in CLASSES if d[c]>0))
    else: print(f"  {gn:18s}: (no genome / no hydrogenase)")
print("\noutput:", f"{OUT}/hydrogenase_class_per_genome_HydDB.tsv")
