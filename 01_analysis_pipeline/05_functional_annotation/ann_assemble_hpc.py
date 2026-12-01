#!/usr/bin/env python3
"""ann_assemble_hpc.py - HPC-side feature assembly (run by the collector).
Defensive: every per-genome/per-tool parse is wrapped; a format surprise in one
unit is logged and skipped, never aborts the table. Emits:
  combined/features_hpc.tsv          (bakta RNA/CRISPR + antiSMASH BGC regions)
  combined/pathway_completeness_matrix.tsv  (gapseq pathways + DRAM KEGG modules)
Raw per-tool outputs remain the primary product; these are the convenience layer.
"""
import os, csv, glob, json, re, sys
ANN = os.path.expandvars("${PROJECT_DIR}/results/annotation")
MANIFEST = f"{ANN}/manifest/genome_manifest.tsv"
OUTF = f"{ANN}/combined/features_hpc.tsv"
OUTM = f"{ANN}/combined/pathway_completeness_matrix.tsv"
FCOLS = ["genome_id","origin","cow","novel_flag","target","tool","feature_type",
         "feature_id","contig","start","end","product","extra"]

prov = {}
if os.path.exists(MANIFEST):
    with open(MANIFEST) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            prov[r["genome_id"]] = (r.get("origin","NA"), r.get("cow","NA"), r.get("novel_flag","NA"))
def P(g): return prov.get(g, ("NA","NA","NA"))

def genomes_in(sub):
    d = f"{ANN}/{sub}"
    return sorted(os.path.basename(p) for p in glob.glob(f"{d}/*") if os.path.isdir(p))

rows = []
def add(g, tool, ftype, fid, contig, start, end, product, extra=""):
    o,c,n = P(g)
    rows.append([g,o,c,n,"rep",tool,ftype,fid,contig,start,end,product,extra])

# ---------- Bakta: keep RNA / CRISPR / signal features (CDS live in per-genome tsv) ----------
KEEP = {"tRNA","rRNA","tmRNA","ncRNA","ncRNA-region","crispr","crispr-array","oriC","oriV","oriT"}
for g in genomes_in("bakta"):
    tsv = f"{ANN}/bakta/{g}/{g}.tsv"
    if not os.path.exists(tsv): continue
    try:
        with open(tsv) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip(): continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 8: continue
                ft = f[1].strip()
                if ft.lower() in {k.lower() for k in KEEP}:
                    add(g,"bakta",ft,f[5] if len(f)>5 else "",f[0],f[2],f[3],f[7])
    except Exception as e:
        print(f"WARN bakta {g}: {e}", file=sys.stderr)

# ---------- antiSMASH: one row per region (product parsed from region gbk) ----------
for g in genomes_in("antismash"):
    for gbk in sorted(glob.glob(f"{ANN}/antismash/{g}/gbk/*.region*.gbk")):
        try:
            prods, contig = [], os.path.basename(gbk).split(".region")[0]
            with open(gbk) as fh:
                for line in fh:
                    m = re.search(r'/product="([^"]+)"', line)
                    if m: prods.append(m.group(1))
            rid = re.search(r'(region\d+)', os.path.basename(gbk))
            add(g,"antismash","BGC", rid.group(1) if rid else os.path.basename(gbk),
                contig,"","",";".join(sorted(set(prods))) or "unknown")
        except Exception as e:
            print(f"WARN antismash {g} {gbk}: {e}", file=sys.stderr)

os.makedirs(f"{ANN}/combined", exist_ok=True)
with open(OUTF,"w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(FCOLS); w.writerows(rows)
print(f"features_hpc: {len(rows)} rows -> {OUTF}")

# ---------- pathway completeness matrix: gapseq pathways + DRAM KEGG modules ----------
# cell value = completeness fraction (0..1). columns prefixed gapseq:/dram: .
mat = {}   # genome -> {col: value}
allcols = set()
def setcell(g, col, val):
    mat.setdefault(g, {})[col] = val; allcols.add(col)

# gapseq *-Pathways.tbl : find ID + Prediction + Completeness columns defensively
for g in genomes_in("gapseq"):
    tbl = None
    for cand in glob.glob(f"{ANN}/gapseq/{g}/*Pathways.tbl") + glob.glob(f"{ANN}/gapseq/{g}/*-all-Pathways.tbl"):
        tbl = cand; break
    if not tbl: continue
    try:
        with open(tbl) as fh:
            lines = [ln for ln in fh if not ln.startswith("#")]   # gapseq prepends # metadata
        if not lines: continue
        rdr = csv.reader(lines, delimiter="\t"); hdr = next(rdr)
        hl = [h.strip().lower() for h in hdr]
        if True:
            def col(*names):
                for nm in names:
                    if nm in hl: return hl.index(nm)
                return None
            ci_id = col("id","pathway"); ci_comp = col("completeness","prediction")
            ci_name = col("name")
            for r in rdr:
                if ci_id is None or ci_id>=len(r): continue
                pid = r[ci_id].strip()
                val = "NA"
                if ci_comp is not None and ci_comp < len(r):
                    raw = r[ci_comp].strip()
                    if raw.lower() in ("true","false"): val = "1" if raw.lower()=="true" else "0"
                    else:
                        try: val = str(round(float(raw.replace('%',''))/(100 if '%' in raw or float(raw)>1 else 1),3))
                        except Exception: val = raw
                if pid: setcell(g, f"gapseq:{pid}", val)
    except Exception as e:
        print(f"WARN gapseq matrix {g}: {e}", file=sys.stderr)

# DRAM distill product.tsv : genome x module fraction (wide). Parse defensively.
for g in genomes_in("dram"):
    for prod in glob.glob(f"{ANN}/dram/{g}/distill/product.tsv") + glob.glob(f"{ANN}/dram/{g}/distill/*product*.tsv"):
        try:
            with open(prod) as fh:
                rdr = csv.reader(fh, delimiter="\t"); hdr = next(rdr)
                for r in rdr:
                    if not r: continue
                    # first col = genome/bin id; remaining = module:value
                    for j in range(1,len(r)):
                        if j < len(hdr) and r[j].strip() not in ("",):
                            try: v = str(round(float(r[j]),3))
                            except Exception: v = r[j].strip()
                            setcell(g, f"dram:{hdr[j].strip()}", v)
            break
        except Exception as e:
            print(f"WARN dram matrix {g}: {e}", file=sys.stderr)

cols = sorted(allcols)
with open(OUTM,"w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(["genome_id"]+cols)
    for g in sorted(mat):
        w.writerow([g]+[mat[g].get(c,"") for c in cols])
print(f"pathway_matrix: {len(mat)} genomes x {len(cols)} cols -> {OUTM}")
