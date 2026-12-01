#!/usr/bin/env python3
"""Build Catalog/RumenCEMG_412reps_master.tsv - one row per representative MAG.
Joins gtdbtk compact taxonomy + novelty_per_rep + CheckM2/provenance on genome_id.
Columns: genome_id cow origin binner checkm2_completeness checkm2_contamination
         mimag_tier gtdb_taxonomy gtdb_novel_species novel_vs_3refs
mimag_tier here is CheckM2-based provisional (rRNA/tRNA confirmation comes from
the functional-annotation Bakta stage)."""
import os, csv, re, glob
CAT = os.path.expandvars("${PROJECT_DIR}/results/catalog")
COMPACT = f"{CAT}/gtdbtk_final/gtdbtk_412_tax_compact.tsv"
NOVELTY = f"{CAT}/novelty_final/novelty_per_rep.tsv"
BACSUM  = f"{CAT}/gtdbtk_final/gtdbtk.bac120.summary.tsv"
REPS    = f"{CAT}/representatives_final"
OUT     = f"{CAT}/RumenCEMG_412reps_master.tsv"
def strip(n): return re.sub(r"\.(fa|fasta|fna)$", "", n)

genomes = sorted(strip(os.path.basename(p)) for p in glob.glob(f"{REPS}/*.fa"))
rows = {g: dict(genome_id=g, cow="NA", origin="NA", binner="NA",
                checkm2_completeness="NA", checkm2_contamination="NA",
                mimag_tier="NA", gtdb_taxonomy="NA",
                gtdb_novel_species="NA", novel_vs_3refs="NA") for g in genomes}

# provenance (cow, binner, comp, con) from CEMG + RF provenance tables
for pf in (f"{CAT}/manifest/bin_provenance.tsv", f"{CAT}/manifest/rf_bin_provenance.tsv"):
    if not os.path.exists(pf): continue
    with open(pf) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        idcol = r.fieldnames[0]
        bcol = next((c for c in r.fieldnames if c.lower() in ("source_binner","binner")), None)
        for rec in r:
            g = strip(rec[idcol])
            if g not in rows: continue
            if rec.get("cow"): rows[g]["cow"] = rec["cow"]
            if bcol and rec.get(bcol): rows[g]["binner"] = rec[bcol]
            if rec.get("completeness"):  rows[g]["checkm2_completeness"] = rec["completeness"]
            if rec.get("contamination"): rows[g]["checkm2_contamination"] = rec["contamination"]

# taxonomy (full lineage) + gtdb_novel_species from GTDB summary/compact
full_tax = {}
if os.path.exists(BACSUM):
    with open(BACSUM) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            full_tax[strip(rec["user_genome"])] = rec.get("classification","NA")
with open(COMPACT) as fh:
    for rec in csv.DictReader(fh, delimiter="\t"):
        g = strip(rec["genome"])
        if g not in rows: continue
        rows[g]["origin"] = rec.get("provenance","NA")
        rows[g]["gtdb_taxonomy"] = full_tax.get(g, "NA")
        sp = (rec.get("species") or "").strip()
        rows[g]["gtdb_novel_species"] = "y" if sp in ("", "s__") else "n"
        if rows[g]["cow"] == "NA":
            m = re.match(r"^(C\d+)_", g);  rows[g]["cow"] = m.group(1) if m else "NA"

# fallbacks: origin from id; binner from id token
for g, d in rows.items():
    if d["origin"] == "NA":
        m = re.match(r"^C\d+_(CEMG|RF)_", g);  d["origin"] = m.group(1) if m else "NA"
    if d["binner"] == "NA":
        m = re.search(r"_(concoct|maxbin2|metabat2|maxbin|metabat|dastool)_", g)
        d["binner"] = m.group(1) if m else "NA"

# novelty vs 3 rumen refs
with open(NOVELTY) as fh:
    for rec in csv.DictReader(fh, delimiter="\t"):
        g = strip(rec["representative"])
        if g in rows: rows[g]["novel_vs_3refs"] = "y" if rec.get("novel_overall")=="Y" else "n"

# provisional MIMAG tier from CheckM2 (rRNA/tRNA confirmation deferred to Bakta)
for d in rows.values():
    try: c, x = float(d["checkm2_completeness"]), float(d["checkm2_contamination"])
    except ValueError: d["mimag_tier"] = "NA"; continue
    d["mimag_tier"] = "HQ*" if (c>90 and x<5) else ("MQ" if (c>=50 and x<10) else "LQ")

cols = ["genome_id","cow","origin","binner","checkm2_completeness","checkm2_contamination",
        "mimag_tier","gtdb_taxonomy","gtdb_novel_species","novel_vs_3refs"]
with open(OUT,"w",newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(cols)
    for g in genomes: w.writerow([rows[g][c] for c in cols])
nsp = sum(1 for g in genomes if rows[g]["gtdb_novel_species"]=="y")
n3  = sum(1 for g in genomes if rows[g]["novel_vs_3refs"]=="y")
hq  = sum(1 for g in genomes if rows[g]["mimag_tier"]=="HQ*")
print(f"master: {len(genomes)} reps -> {OUT}")
print(f"  gtdb_novel_species(y)={nsp}  novel_vs_3refs(y)={n3}  CheckM2-HQ*={hq}")
