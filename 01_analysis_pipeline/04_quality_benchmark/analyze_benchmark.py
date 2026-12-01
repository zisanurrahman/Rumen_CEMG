#!/usr/bin/env python3
# =============================================================================
# analyze_benchmark.py - CEMG vs published direct-metagenomic rumen catalogues
# Uniform CheckM2 v1.0.2 (same DB) genome-quality benchmark.
#
# Inputs (all CheckM2 1.0.2, same DB):
#   OUR CEMG reps (412)  : master TSV (checkm2_completeness/contamination)
#   OUR CEMG bins (827)  : genomeInfo.csv  (secondary panel; unit != reps)
#   anderson/hungate/mgnify/rug : BENCH/results/<cat>_quality_report.tsv
#
# Common basis: apply the SAME completeness floor (>=50 and >=80) to every set,
# then per catalogue report n, median completeness, median contamination,
# %HQ (>=90 comp & <=5 contam), %near-complete (>=95 comp & <=5 contam).
# =============================================================================
import os, sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BENCH   = os.path.expandvars("${WORK_DIR}/quality_benchmark")
CATROOT = os.path.expandvars("${PROJECT_DIR}/results/catalog")
OUTDIR  = os.path.join(CATROOT, "quality_benchmark")
os.makedirs(OUTDIR, exist_ok=True)

MASTER   = os.path.join(CATROOT, "RumenCEMG_412reps_master.tsv")
GINFO827 = os.path.join(CATROOT, "genomeInfo.csv")

# label -> (kind, path). kind: master | ginfo | qr(quality_report)
SOURCES = [
    ("CEMG reps (this study)", "rep",  "master", MASTER),
    ("CEMG bins (this study)", "bin",  "ginfo",  GINFO827),
    ("Anderson 2021",          "rep",  "qr",     os.path.join(BENCH, "results", "anderson_quality_report.tsv")),
    ("MGnify cow-rumen",       "rep",  "qr",     os.path.join(BENCH, "results", "mgnify_quality_report.tsv")),
    ("Hungate1000",            "rep",  "qr",     os.path.join(BENCH, "results", "hungate_quality_report.tsv")),
    ("RUG (Stewart 2019)",     "rep",  "qr",     os.path.join(BENCH, "results", "rug_quality_report.tsv")),
]

def load(kind, path):
    if not os.path.exists(path):
        return None
    if kind == "master":
        d = pd.read_csv(path, sep="\t")
        return pd.DataFrame({"completeness": pd.to_numeric(d["checkm2_completeness"], errors="coerce"),
                             "contamination": pd.to_numeric(d["checkm2_contamination"], errors="coerce")}).dropna()
    if kind == "ginfo":
        d = pd.read_csv(path)
        return pd.DataFrame({"completeness": pd.to_numeric(d["completeness"], errors="coerce"),
                             "contamination": pd.to_numeric(d["contamination"], errors="coerce")}).dropna()
    # CheckM2 quality_report.tsv: Name  Completeness  Contamination  ...
    d = pd.read_csv(path, sep="\t")
    return pd.DataFrame({"completeness": pd.to_numeric(d["Completeness"], errors="coerce"),
                         "contamination": pd.to_numeric(d["Contamination"], errors="coerce")}).dropna()

data = {}
for label, unit, kind, path in SOURCES:
    df = load(kind, path)
    if df is None:
        print(f"[skip] {label}: missing {path}")
        continue
    data[label] = (unit, df)
    print(f"[load] {label}: n={len(df)}  ({path})")

def stats_at_floor(df, floor):
    s = df[df["completeness"] >= floor]
    n = len(s)
    if n == 0:
        return dict(n=0, median_completeness=np.nan, median_contamination=np.nan,
                    n_HQ=0, pct_HQ=np.nan, n_nearcomplete=0, pct_nearcomplete=np.nan)
    hq = ((s["completeness"] >= 90) & (s["contamination"] <= 5)).sum()
    nc = ((s["completeness"] >= 95) & (s["contamination"] <= 5)).sum()
    return dict(n=n,
                median_completeness=round(float(s["completeness"].median()), 2),
                median_contamination=round(float(s["contamination"].median()), 2),
                n_HQ=int(hq), pct_HQ=round(100.0*hq/n, 1),
                n_nearcomplete=int(nc), pct_nearcomplete=round(100.0*nc/n, 1))

rows = []
for label, (unit, df) in data.items():
    for floor in (50, 80):
        st = stats_at_floor(df, floor)
        rows.append(dict(catalogue=label, unit=unit, completeness_floor=floor,
                         n_total_no_floor=len(df), **st))
merged = pd.DataFrame(rows)
merged_path = os.path.join(OUTDIR, "merged_quality_table.tsv")
merged.to_csv(merged_path, sep="\t", index=False)
print("\n=== MERGED QUALITY TABLE ===")
print(merged.to_string(index=False))
print(f"\n[write] {merged_path}")

# ---- also a compact human-readable pivot per floor -------------------------
with open(os.path.join(OUTDIR, "merged_quality_table.md"), "w") as fh:
    fh.write("# CEMG vs direct-metagenomic rumen catalogues — uniform CheckM2 v1.0.2\n\n")
    fh.write("HQ = completeness >=90 & contamination <=5 (fraction of the floored set). "
             "Near-complete = completeness >=95 & contamination <=5.\n\n")
    for floor in (50, 80):
        fh.write(f"\n## Completeness floor >= {floor}%\n\n")
        sub = merged[merged.completeness_floor == floor]
        cols = ["catalogue","unit","n","median_completeness","median_contamination",
                "n_HQ","pct_HQ","n_nearcomplete","pct_nearcomplete"]
        fh.write("| " + " | ".join(cols) + " |\n")
        fh.write("|" + "|".join(["---"]*len(cols)) + "|\n")
        for _, r in sub.iterrows():
            fh.write("| " + " | ".join(str(r[c]) for c in cols) + " |\n")
print(f"[write] {os.path.join(OUTDIR,'merged_quality_table.md')}")

# =============================================================================
# FIGURE - CEMG reps vs each catalogue (primary). Uses reps unit + CEMG bins panel.
# =============================================================================
# order: CEMG reps first (highlight), then externals; CEMG bins last as context
order = [l for l in ["CEMG reps (this study)","RUG (Stewart 2019)","Anderson 2021",
                     "MGnify cow-rumen","Hungate1000","CEMG bins (this study)"] if l in data]
CEMG  = "CEMG reps (this study)"
palette = {
    "CEMG reps (this study)": "#1b7837",  # green highlight
    "CEMG bins (this study)": "#7fbf7b",
    "RUG (Stewart 2019)":     "#2166ac",
    "Anderson 2021":          "#4393c3",
    "MGnify cow-rumen":       "#92c5de",
    "Hungate1000":            "#f4a582",
}
labels_short = {"CEMG reps (this study)":"CEMG\nreps","CEMG bins (this study)":"CEMG\nbins",
                "RUG (Stewart 2019)":"RUG","Anderson 2021":"Anderson",
                "MGnify cow-rumen":"MGnify","Hungate1000":"Hungate"}

fig = plt.figure(figsize=(15, 10))
gs  = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.22)

FLOOR_FIG = 50  # distributions shown at >=50 floor (MIMAG MQ floor)
def floored(label):
    unit, df = data[label]
    return df[df["completeness"] >= FLOOR_FIG]

# Panel A: completeness violins
axA = fig.add_subplot(gs[0,0])
vals = [floored(l)["completeness"].values for l in order]
parts = axA.violinplot(vals, showmedians=True, showextrema=False, widths=0.85)
for i,b in enumerate(parts['bodies']):
    b.set_facecolor(palette[order[i]]); b.set_alpha(0.85); b.set_edgecolor("black"); b.set_linewidth(0.5)
parts['cmedians'].set_color("black"); parts['cmedians'].set_linewidth(1.5)
axA.set_xticks(range(1,len(order)+1)); axA.set_xticklabels([labels_short[l] for l in order])
axA.set_ylabel("Completeness (%)"); axA.set_title("A  Completeness distribution (genomes ≥50% complete)", loc="left", fontweight="bold")
axA.axhline(90, ls="--", c="grey", lw=0.8); axA.set_ylim(48,101)

# Panel B: contamination distributions (clipped view)
axB = fig.add_subplot(gs[0,1])
valsc = [np.clip(floored(l)["contamination"].values, 0, 20) for l in order]
parts = axB.violinplot(valsc, showmedians=True, showextrema=False, widths=0.85)
for i,b in enumerate(parts['bodies']):
    b.set_facecolor(palette[order[i]]); b.set_alpha(0.85); b.set_edgecolor("black"); b.set_linewidth(0.5)
parts['cmedians'].set_color("black"); parts['cmedians'].set_linewidth(1.5)
axB.set_xticks(range(1,len(order)+1)); axB.set_xticklabels([labels_short[l] for l in order])
axB.set_ylabel("Contamination (%, clipped at 20)"); axB.set_title("B  Contamination distribution (genomes ≥50% complete)", loc="left", fontweight="bold")
axB.axhline(5, ls="--", c="grey", lw=0.8); axB.set_ylim(-0.5,20)

# Panel C: %HQ bars at both floors (reps-only, drop CEMG bins for headline)
axC = fig.add_subplot(gs[1,0])
order_rep = [l for l in order if data[l][0]=="rep"]
x = np.arange(len(order_rep)); w = 0.38
hq50 = [merged[(merged.catalogue==l)&(merged.completeness_floor==50)]["pct_HQ"].values[0] for l in order_rep]
hq80 = [merged[(merged.catalogue==l)&(merged.completeness_floor==80)]["pct_HQ"].values[0] for l in order_rep]
b1=axC.bar(x-w/2, hq50, w, label="≥50% floor", color=[palette[l] for l in order_rep], edgecolor="black", lw=0.5)
b2=axC.bar(x+w/2, hq80, w, label="≥80% floor", color=[palette[l] for l in order_rep], edgecolor="black", lw=0.5, hatch="///", alpha=0.7)
for bars in (b1,b2):
    for r in bars:
        h=r.get_height()
        if not np.isnan(h): axC.annotate(f"{h:.0f}", (r.get_x()+r.get_width()/2, h), ha="center", va="bottom", fontsize=8)
axC.set_xticks(x); axC.set_xticklabels([labels_short[l] for l in order_rep])
axC.set_ylabel("% high-quality (≥90% comp, ≤5% contam)")
axC.set_title("C  High-quality fraction (reps vs reps), matched floors", loc="left", fontweight="bold")
axC.legend(frameon=False); axC.set_ylim(0, max([v for v in hq50+hq80 if not np.isnan(v)]+[10])*1.18)

# Panel D: completeness ECDF
axD = fig.add_subplot(gs[1,1])
for l in order:
    v = np.sort(floored(l)["completeness"].values)
    if len(v)==0: continue
    y = np.arange(1,len(v)+1)/len(v)
    axD.plot(v, y, label=labels_short[l].replace("\n"," "), color=palette[l],
             lw=2.2 if l==CEMG else 1.4, alpha=0.95 if l==CEMG else 0.8)
axD.set_xlabel("Completeness (%)"); axD.set_ylabel("Cumulative fraction")
axD.set_title("D  Completeness ECDF (genomes ≥50% complete)", loc="left", fontweight="bold")
axD.axvline(90, ls="--", c="grey", lw=0.8); axD.legend(frameon=False, fontsize=8, loc="upper left")
axD.set_xlim(50,100)

fig.suptitle("Genome quality: CEMG catalogue vs published direct-metagenomic rumen MAG catalogues (uniform CheckM2 v1.0.2)",
             fontsize=13, fontweight="bold", y=0.98)
figpath = os.path.join(OUTDIR, "quality_benchmark_figure.png")
fig.savefig(figpath, dpi=200, bbox_inches="tight")
fig.savefig(figpath.replace(".png",".pdf"), bbox_inches="tight")
print(f"[write] {figpath}")
print("DONE")
