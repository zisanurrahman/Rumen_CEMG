#!/usr/bin/env python3
"""
ann_00_build_manifest.py - Rumen CEMG functional-annotation genome manifest.

Idempotent + backfill-aware. Reads whatever inputs currently exist and fills the
columns it can; re-run after GTDB-Tk (taxonomy) and after Bakta (tRNA/rRNA/MIMAG).

Output: results/annotation/manifest/genome_manifest.tsv
Columns: genome_id origin cow novel_flag checkm2_comp checkm2_con genome_size
         gc n50 n_contigs n_tRNA rRNA_5S rRNA_16S rRNA_23S mimag_tier gtdb_taxonomy

Provenance (origin=CEMG|RF, cow=C{n}) is parsed from the immutable genome_id.
"""
import os, sys, glob, csv, re

CAT = os.path.expandvars("${PROJECT_DIR}/results/catalog")
ANN = os.path.expandvars("${PROJECT_DIR}/results/annotation")
REPS = os.path.join(CAT, "representatives_final")
CHECKM2 = os.path.join(CAT, "checkm2", "quality_report.tsv")
NOVELTY = os.path.join(CAT, "novelty_final", "novelty_per_rep.tsv")
GTDB = os.path.join(CAT, "gtdbtk_final")
BAKTA = os.path.join(ANN, "bakta")
OUT = os.path.join(ANN, "manifest", "genome_manifest.tsv")

def gid(name):  # strip trailing .fa/.fasta/.fna
    return re.sub(r"\.(fa|fasta|fna)$", "", name)

# ---- genome list (the 412 reps) ----
genomes = sorted(gid(os.path.basename(p)) for p in glob.glob(os.path.join(REPS, "*.fa")))
if not genomes:
    sys.exit(f"ERROR: no reps under {REPS}")

rows = {}
for g in genomes:
    m = re.match(r"^(C\d+)_(CEMG|RF)_", g)
    cow    = m.group(1) if m else "NA"
    origin = m.group(2) if m else "NA"
    rows[g] = dict(genome_id=g, origin=origin, cow=cow, novel_flag="NA",
                   checkm2_comp="NA", checkm2_con="NA", genome_size="NA",
                   gc="NA", n50="NA", n_contigs="NA",
                   n_tRNA="NA", rRNA_5S="0", rRNA_16S="0", rRNA_23S="0",
                   mimag_tier="pending_bakta", gtdb_taxonomy="NA")

# ---- novelty ----
if os.path.exists(NOVELTY):
    with open(NOVELTY) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for rec in r:
            g = gid(rec["representative"])
            if g in rows:
                rows[g]["novel_flag"] = rec.get("novel_overall", "NA")

# ---- CheckM2 ----
if os.path.exists(CHECKM2):
    with open(CHECKM2) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for rec in r:
            g = gid(rec["Name"])
            if g in rows:
                rows[g]["checkm2_comp"] = rec.get("Completeness", "NA")
                rows[g]["checkm2_con"]  = rec.get("Contamination", "NA")
                rows[g]["genome_size"]  = rec.get("Genome_Size", "NA")
                rows[g]["gc"]           = rec.get("GC_Content", "NA")
                rows[g]["n50"]          = rec.get("Contig_N50", "NA")
                rows[g]["n_contigs"]    = rec.get("Total_Contigs", "NA")

# ---- GTDB taxonomy (backfill; present only after GTDB-Tk has run) ----
for summ in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv"):
    p = os.path.join(GTDB, summ)
    if os.path.exists(p):
        with open(p) as fh:
            r = csv.DictReader(fh, delimiter="\t")
            for rec in r:
                g = gid(rec.get("user_genome", ""))
                if g in rows:
                    rows[g]["gtdb_taxonomy"] = rec.get("classification", "NA")

# ---- Bakta tRNA/rRNA + MIMAG tier (backfill; present only after Bakta) ----
def parse_bakta(g):
    """Return (n_tRNA, has5S, has16S, has23S) from bakta per-genome TSV, or None."""
    tsv = os.path.join(BAKTA, g, f"{g}.tsv")
    if not os.path.exists(tsv):
        return None
    ntrna = 0; r5 = r16 = r23 = False
    with open(tsv) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            ftype = f[1].strip(); product = f[7].lower()
            if ftype == "tRNA":
                ntrna += 1
            elif ftype == "rRNA":
                if "5s" in product:  r5 = True
                if "16s" in product: r16 = True
                if "23s" in product: r23 = True
    return ntrna, r5, r16, r23

for g in genomes:
    b = parse_bakta(g)
    if b is None:
        continue
    ntrna, r5, r16, r23 = b
    rows[g]["n_tRNA"]  = str(ntrna)
    rows[g]["rRNA_5S"] = "1" if r5 else "0"
    rows[g]["rRNA_16S"] = "1" if r16 else "0"
    rows[g]["rRNA_23S"] = "1" if r23 else "0"
    # MIMAG (Bowers 2017): HQ needs >90% comp, <5% contam, 5S+16S+23S rRNA, >=18 tRNAs.
    try:
        comp = float(rows[g]["checkm2_comp"]); con = float(rows[g]["checkm2_con"])
    except ValueError:
        comp = con = None
    if comp is not None and comp > 90 and con < 5 and r5 and r16 and r23 and ntrna >= 18:
        rows[g]["mimag_tier"] = "HQ"
    elif comp is not None and comp >= 50 and con < 10:
        rows[g]["mimag_tier"] = "MQ"
    elif comp is not None:
        rows[g]["mimag_tier"] = "LQ"
    else:
        rows[g]["mimag_tier"] = "NA"

# ---- write ----
cols = ["genome_id","origin","cow","novel_flag","checkm2_comp","checkm2_con",
        "genome_size","gc","n50","n_contigs","n_tRNA","rRNA_5S","rRNA_16S",
        "rRNA_23S","mimag_tier","gtdb_taxonomy"]
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(cols)
    for g in genomes:
        w.writerow([rows[g][c] for c in cols])

# ---- console summary ----
n = len(genomes)
nov = sum(1 for g in genomes if rows[g]["novel_flag"] == "Y")
tax = sum(1 for g in genomes if rows[g]["gtdb_taxonomy"] not in ("NA", ""))
bak = sum(1 for g in genomes if rows[g]["mimag_tier"] != "pending_bakta")
hq  = sum(1 for g in genomes if rows[g]["mimag_tier"] == "HQ")
print(f"manifest: {n} genomes -> {OUT}")
print(f"  novel(Y)={nov}  taxonomy_filled={tax}/{n}  bakta_filled={bak}/{n}  MIMAG_HQ={hq}")
