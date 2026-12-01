#!/usr/bin/env python3
"""STAGE D - H1 (retained diversity) + H2 (enhanced detection via differential coverage) figures.
Inputs: votu_abundance_matrix.tsv, votu_detection_matrix.tsv, sample_metadata.tsv.
Outputs: fig_H1_diversity.pdf, fig_H2_differential_detection.pdf + underlying tables + summary."""
import argparse, sys
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CEMG_C = "#1b9e77"   # teal
RF_C   = "#d95f02"   # orange
COWS = [f"C{i}" for i in range(1, 10)]

def load_matrix(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        samples = hdr[2:]
        votus = []; src = []; M = []
        for line in fh:
            p = line.rstrip("\n").split("\t")
            votus.append(p[0]); src.append(p[1])
            M.append([float(x) for x in p[2:]])
    return votus, src, samples, np.array(M) if M else np.zeros((0, len(samples)))

def load_meta(path):
    meta = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            s, t, c, m = line.rstrip("\n").split("\t")
            meta[s] = {"type": t, "cow": c, "media": m}
    return meta

def shannon(vec):
    v = vec[vec > 0]
    if v.size == 0:
        return 0.0
    p = v / v.sum()
    return float(-(p * np.log(p)).sum())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rpkm", required=True)
    ap.add_argument("--det", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    votus, src, samples, R = load_matrix(a.rpkm)
    _, _, samples_d, D = load_matrix(a.det)
    assert samples == samples_d, "sample order mismatch"
    meta = load_meta(a.meta)
    types = np.array([meta[s]["type"].upper() for s in samples])
    cows  = np.array([meta[s]["cow"] for s in samples])
    is_cemg = types != "RF"; is_rf = types == "RF"
    S = len(samples); nV = len(votus)
    log = open(a.summary, "w")
    def pr(*x):
        print(*x); print(*x, file=log)
    pr(f"STAGE D — {nV} vOTUs x {S} samples (CEMG={is_cemg.sum()}, RF={is_rf.sum()})")

    # per-sample richness (detection) + Shannon (rpkm)
    richness = D.sum(axis=0).astype(int) if nV else np.zeros(S, int)
    shan = np.array([shannon(R[:, j]) for j in range(S)]) if nV else np.zeros(S)

    # ---------- H1: paired per-cow CEMG-cumulative vs RF ----------
    cemg_cum = []; rf_rich = []; per_cow_rows = []
    for c in COWS:
        cmask = is_cemg & (cows == c)
        rmask = is_rf & (cows == c)
        cum = int((D[:, cmask].sum(axis=1) > 0).sum()) if cmask.any() and nV else 0
        rfr = int((D[:, rmask].sum(axis=1) > 0).sum()) if rmask.any() and nV else 0
        cemg_cum.append(cum); rf_rich.append(rfr)
        per_cow_rows.append((c, cmask.sum(), cum, rfr))
    cemg_cum = np.array(cemg_cum); rf_rich = np.array(rf_rich)
    try:
        wst, wp = stats.wilcoxon(cemg_cum, rf_rich, alternative="greater")
    except ValueError:
        wst, wp = float("nan"), float("nan")
    pr("H1 per-cow CEMG-cumulative vs RF richness (detection covfrac>=0.75):")
    for c, npl, cum, rfr in per_cow_rows:
        pr(f"  {c}: CEMG_plates={npl} CEMG_cumulative_vOTUs={cum}  RF_vOTUs={rfr}")
    pr(f"  paired Wilcoxon (CEMG>RF): V={wst}  p={wp:.4g}")
    pr(f"  median per-sample richness: CEMG={int(np.median(richness[is_cemg])) if is_cemg.any() else 0}  "
       f"RF={int(np.median(richness[is_rf])) if is_rf.any() else 0}")

    with open(f"{a.outdir}/H1_percow_richness.tsv", "w") as t:
        t.write("cow\tn_cemg_plates\tcemg_cumulative_vOTUs\trf_vOTUs\n")
        for c, npl, cum, rfr in per_cow_rows:
            t.write(f"{c}\t{npl}\t{cum}\t{rfr}\n")

    # ---------- H1 figure ----------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    # (a) per-sample richness violin
    d1 = [richness[is_cemg], richness[is_rf]]
    parts = ax[0].violinplot(d1, showmeans=False, showmedians=True)
    for pc, col in zip(parts['bodies'], [CEMG_C, RF_C]):
        pc.set_facecolor(col); pc.set_alpha(0.6)
    ax[0].set_xticks([1, 2]); ax[0].set_xticklabels([f"CEMG\n(n={is_cemg.sum()})", f"RF\n(n={is_rf.sum()})"])
    ax[0].set_ylabel("per-sample vOTU richness"); ax[0].set_title("(a) Per-sample richness")
    # (b) per-sample Shannon violin
    d2 = [shan[is_cemg], shan[is_rf]]
    parts = ax[1].violinplot(d2, showmeans=False, showmedians=True)
    for pc, col in zip(parts['bodies'], [CEMG_C, RF_C]):
        pc.set_facecolor(col); pc.set_alpha(0.6)
    ax[1].set_xticks([1, 2]); ax[1].set_xticklabels(["CEMG", "RF"])
    ax[1].set_ylabel("Shannon (RPKM)"); ax[1].set_title("(b) Per-sample Shannon")
    # (c) paired per-cow CEMG-cumulative vs RF
    x = np.arange(len(COWS))
    for i in range(len(COWS)):
        ax[2].plot([0, 1], [rf_rich[i], cemg_cum[i]], "-", color="grey", alpha=0.5, zorder=1)
    ax[2].scatter([0]*len(COWS), rf_rich, color=RF_C, zorder=2, label="RF")
    ax[2].scatter([1]*len(COWS), cemg_cum, color=CEMG_C, zorder=2, label="CEMG (cumulative)")
    ax[2].set_xticks([0, 1]); ax[2].set_xticklabels(["RF", "CEMG panel"])
    ax[2].set_ylabel("vOTUs detected per cow")
    ax[2].set_title(f"(c) Paired per-cow (Wilcoxon p={wp:.3g})")
    ax[2].legend(fontsize=8)
    fig.suptitle("H1 — CEMG retains virome diversity", fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(f"{a.outdir}/fig_H1_diversity.pdf")
    plt.close(fig)

    # ---------- accumulation curves (unique vOTUs vs n samples) ----------
    def accumulation(mask, nperm=50, seed=0):
        rng = np.random.default_rng(seed)
        idx = np.where(mask)[0]
        if idx.size == 0 or nV == 0:
            return np.array([]), np.array([])
        present = (D[:, idx] > 0)
        curves = []
        for _ in range(nperm):
            order = rng.permutation(idx.size)
            seen = np.zeros(nV, bool); cur = []
            for k in order:
                seen |= present[:, k]; cur.append(seen.sum())
            curves.append(cur)
        curves = np.array(curves)
        return np.arange(1, idx.size+1), curves.mean(axis=0)

    xc, yc = accumulation(is_cemg)
    xr, yr = accumulation(is_rf)
    fig2, axA = plt.subplots(figsize=(6, 4.5))
    if xc.size: axA.plot(xc, yc, "-", color=CEMG_C, label="CEMG plates")
    if xr.size: axA.plot(xr, yr, "-", color=RF_C, label="RF samples")
    axA.set_xlabel("number of samples"); axA.set_ylabel("cumulative unique vOTUs")
    axA.set_title("vOTU accumulation: CEMG panel vs RF"); axA.legend()
    fig2.tight_layout(); fig2.savefig(f"{a.outdir}/fig_H1_accumulation.pdf"); plt.close(fig2)

    # ---------- H2: differential coverage ----------
    # detection split
    det_cemg = (D[:, is_cemg].sum(axis=1) > 0)
    det_rf = (D[:, is_rf].sum(axis=1) > 0)
    n_cemg_only = int((det_cemg & ~det_rf).sum())
    n_rf_only = int((~det_cemg & det_rf).sum())
    n_both = int((det_cemg & det_rf).sum())
    pr(f"H2 read-mapping detection: CEMG-only={n_cemg_only}  RF-only={n_rf_only}  both={n_both}")

    # differential-coverage set: undetected in that cow's RF but high in >=1 of that cow's plates
    hidden = 0; hidden_votus = []
    for c in COWS:
        cmask = is_cemg & (cows == c); rmask = is_rf & (cows == c)
        if not cmask.any() or not rmask.any() or nV == 0:
            continue
        rf_det = (D[:, rmask].sum(axis=1) > 0)
        plate_det = (D[:, cmask] > 0)
        maxplate_rpkm = R[:, cmask].max(axis=1)
        # hidden: not detected in RF, detected in >=1 plate with RPKM in top decile of that cow's plate signal
        thr = np.percentile(maxplate_rpkm[maxplate_rpkm > 0], 75) if (maxplate_rpkm > 0).any() else 0
        mask_hidden = (~rf_det) & (plate_det.sum(axis=1) >= 1) & (maxplate_rpkm >= thr)
        for vi in np.where(mask_hidden)[0]:
            hidden_votus.append((c, votus[vi], float(maxplate_rpkm[vi]), int(plate_det[vi].sum())))
        hidden += int(mask_hidden.sum())
    pr(f"H2 differential-coverage 'hidden virome' set (RF-undetected, high in >=1 plate, >=75th pct): {hidden}")
    with open(f"{a.outdir}/H2_hidden_virome.tsv", "w") as t:
        t.write("cow\tvOTU\tmax_plate_rpkm\tn_plates_detected\n")
        for c, v, mr, npl in sorted(hidden_votus, key=lambda z: -z[2]):
            t.write(f"{c}\t{v}\t{mr:.3f}\t{npl}\n")

    # cumulative recovery vs number of plates (per cow) + RF baseline
    fig3, ax3 = plt.subplots(figsize=(7, 4.8))
    rng = np.random.default_rng(1)
    for c in COWS:
        cmask = is_cemg & (cows == c); rmask = is_rf & (cows == c)
        idx = np.where(cmask)[0]
        if idx.size == 0 or nV == 0:
            continue
        present = (D[:, idx] > 0)
        curves = []
        for _ in range(30):
            order = rng.permutation(idx.size)
            seen = np.zeros(nV, bool); cur = []
            for k in order:
                seen |= present[:, k]; cur.append(seen.sum())
            curves.append(cur)
        mean_curve = np.array(curves).mean(axis=0)
        ax3.plot(np.arange(1, idx.size+1), mean_curve, "-", color=CEMG_C, alpha=0.5)
        rf_base = int((D[:, rmask].sum(axis=1) > 0).sum()) if rmask.any() else 0
        ax3.plot(idx.size, rf_base, "o", color=RF_C, markersize=4)
    ax3.plot([], [], "-", color=CEMG_C, label="CEMG cumulative (per cow)")
    ax3.plot([], [], "o", color=RF_C, label="RF baseline (per cow)")
    ax3.set_xlabel("number of CEMG plates added"); ax3.set_ylabel("cumulative unique vOTUs")
    ax3.set_title("H2 — plates recover incremental vOTUs beyond RF"); ax3.legend(fontsize=8)
    fig3.tight_layout(); fig3.savefig(f"{a.outdir}/fig_H2_cumulative_recovery.pdf"); plt.close(fig3)

    # H2 main figure: detection bar + example heatmap
    fig4, ax4 = plt.subplots(1, 2, figsize=(13, 5))
    ax4[0].bar(["CEMG-only", "shared", "RF-only"], [n_cemg_only, n_both, n_rf_only],
               color=[CEMG_C, "#7570b3", RF_C])
    ax4[0].set_ylabel("vOTUs (read-mapping detection)")
    ax4[0].set_title(f"(a) Detection: {n_cemg_only} CEMG-only vs {n_rf_only} RF-only")
    for i, v in enumerate([n_cemg_only, n_both, n_rf_only]):
        ax4[0].text(i, v, str(v), ha="center", va="bottom", fontsize=9)
    # heatmap: top differential vOTUs for the cow with most hidden vOTUs
    if hidden_votus:
        from collections import Counter
        top_cow = Counter(h[0] for h in hidden_votus).most_common(1)[0][0]
    else:
        top_cow = "C1"
    cmask = is_cemg & (cows == top_cow)
    plate_names = [meta[samples[j]]["media"] for j in np.where(cmask)[0]]
    sub = R[:, cmask]
    rf_j = np.where(is_rf & (cows == top_cow))[0]
    if rf_j.size:
        sub_full = np.column_stack([R[:, rf_j[0]], sub]); cols = ["RF"] + plate_names
    else:
        sub_full = sub; cols = plate_names
    top_idx = np.argsort(-sub.max(axis=1))[:30]
    hm = np.log10(sub_full[top_idx] + 1)
    im = ax4[1].imshow(hm, aspect="auto", cmap="viridis")
    ax4[1].set_xticks(range(len(cols))); ax4[1].set_xticklabels(cols, rotation=90, fontsize=7)
    ax4[1].set_yticks([]); ax4[1].set_ylabel(f"top 30 vOTUs ({top_cow})")
    ax4[1].set_title(f"(b) Differential coverage across {top_cow} plates")
    fig4.colorbar(im, ax=ax4[1], label="log10(RPKM+1)")
    fig4.suptitle("H2 — CEMG enhances detection via differential coverage", fontweight="bold")
    fig4.tight_layout(rect=[0, 0, 1, 0.95])
    fig4.savefig(f"{a.outdir}/fig_H2_differential_detection.pdf"); plt.close(fig4)

    pr("STAGE D figures written: fig_H1_diversity.pdf, fig_H1_accumulation.pdf, "
       "fig_H2_differential_detection.pdf, fig_H2_cumulative_recovery.pdf")
    log.close()

if __name__ == "__main__":
    main()
