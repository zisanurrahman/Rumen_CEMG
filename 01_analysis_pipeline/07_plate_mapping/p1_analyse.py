#!/usr/bin/env python3
"""Per-plate genome mapping: which media enriched which MAGs / CAZyme guilds.

Inputs : p1_mag_coverm/{SID}.tsv  (CoverM genome mode, 412 rows)
         p1_mag_coverm/{SID}.libsize
         results/mag_fibre_guilds.tsv
Outputs: mag_by_medium_detection.tsv, cazyme_guild_by_medium.tsv,
         media_accumulation.tsv, mag_unique_medium.tsv, p1_summary.txt

RPKM note: CoverM's RPKM denominator is reads MAPPED TO THIS REFERENCE, not the
sequenced library. CEMG plates and RF libraries recruit to the 412-rep catalogue at
very different rates, so raw CoverM RPKM is not comparable across sample types.
We recompute a library-normalised RPKM from Read Count / Length / library size and
use that for every cross-sample statement.
"""
import os, sys, csv, math, random, itertools
from collections import defaultdict

BASE = os.path.expandvars("${PROJECT_DIR}")
WORK = f"{BASE}/coauthor_rev_2026-08"
CM   = f"{WORK}/p1_mag_coverm"
OUT  = f"{WORK}/results"
DET_COVFRAC = 0.5
EXISTING_PANEL = ["CBA", "M9_inulin", "RM02"]   # cross-validated three-medium panel (Fig 3)
GUILDS = ["cellulolytic", "hemicellulolytic", "pectinolytic", "amylolytic"]
random.seed(42)

def load_meta():
    rows = []
    with open(f"{BASE}/metadata/read_based_samples.tsv") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2: continue
            typ, sid = p[0], p[1]
            if typ == "CEMG":
                cow, medium = sid.split("_", 1)
            else:
                cow, medium = sid.replace("_RF", ""), "RF"
            rows.append((typ, sid, cow, medium))
    return rows

def main():
    meta = load_meta()
    have = [m for m in meta if os.path.exists(f"{CM}/{m[1]}.done")]
    print(f"[p1] {len(have)}/{len(meta)} samples with completed CoverM", file=sys.stderr)
    if len(have) < len(meta):
        missing = [m[1] for m in meta if not os.path.exists(f"{CM}/{m[1]}.done")]
        print(f"[p1] MISSING: {missing}", file=sys.stderr)
        sys.exit("[p1] refusing to build matrices from an incomplete run")

    libsize = {}
    for _, sid, _, _ in have:
        with open(f"{CM}/{sid}.libsize") as fh:
            p = fh.read().rstrip("\n").split("\t")
            libsize[sid] = int(p[2])

    # ---- read matrices -------------------------------------------------
    covfrac = defaultdict(dict); rpkm_lib = defaultdict(dict); counts = defaultdict(dict)
    glen = {}
    for _, sid, _, _ in have:
        with open(f"{CM}/{sid}.tsv") as fh:
            rd = csv.reader(fh, delimiter="\t"); next(rd)
            for row in rd:
                g = row[0]
                if g == "unmapped": continue
                cf, cnt, ln = float(row[2]), float(row[3]), float(row[4])
                covfrac[g][sid] = cf
                counts[g][sid] = cnt
                glen[g] = ln
                rpkm_lib[g][sid] = (cnt / (ln/1000.0) / (libsize[sid]/1e6)) if ln > 0 and libsize[sid] > 0 else 0.0
    mags = sorted(covfrac)
    print(f"[p1] {len(mags)} MAGs x {len(have)} samples", file=sys.stderr)

    guilds = {}
    with open(f"{OUT}/mag_fibre_guilds.tsv") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            guilds[r["genome_id"]] = {g: int(r[f"is_{g}"]) for g in GUILDS}
    nog = [g for g in mags if g not in guilds]
    if nog:
        print(f"[p1] WARNING {len(nog)} MAGs absent from guild table", file=sys.stderr)

    cemg = [m for m in have if m[0] == "CEMG"]
    rf   = [m for m in have if m[0] == "RF"]
    media = sorted({m[3] for m in cemg})
    cows  = sorted({m[2] for m in cemg})
    print(f"[p1] {len(media)} media x {len(cows)} cows; {len(rf)} RF libraries", file=sys.stderr)

    det = lambda g, sid: covfrac[g].get(sid, 0.0) >= DET_COVFRAC

    # ---- (1) MAG x (cow,medium) long table -----------------------------
    with open(f"{OUT}/mag_by_medium_detection.tsv", "w") as fh:
        fh.write("genome_id\tsample\ttype\tcow\tmedium\tcovered_fraction\trpkm_coverm_raw\trpkm_libnorm\tread_count\tdetected\t"
                 + "\t".join(f"is_{g}" for g in GUILDS) + "\n")
        for _, sid, cow, medium in have:
            typ = "CEMG" if medium != "RF" else "RF"
            for g in mags:
                gl = guilds.get(g, {k: 0 for k in GUILDS})
                fh.write(f"{g}\t{sid}\t{typ}\t{cow}\t{medium}\t{covfrac[g].get(sid,0):.6f}\t"
                         f"NA\t{rpkm_lib[g].get(sid,0):.6g}\t{int(counts[g].get(sid,0))}\t"
                         f"{1 if det(g,sid) else 0}\t" + "\t".join(str(gl[k]) for k in GUILDS) + "\n")

    # ---- (2) per-medium detection summary ------------------------------
    # detected_on[medium] = set of MAGs detected on that medium in >=1 cow
    detected_on = {med: set() for med in media}
    per_cow_med = {}                       # (cow,med) -> n MAGs detected
    for _, sid, cow, medium in cemg:
        n = 0
        for g in mags:
            if det(g, sid):
                detected_on[medium].add(g); n += 1
        per_cow_med[(cow, medium)] = n
    rf_detected = set()
    per_rf = {}
    for _, sid, cow, _ in rf:
        n = 0
        for g in mags:
            if det(g, sid):
                rf_detected.add(g); n += 1
        per_rf[cow] = n

    # ---- (3) unique-to-one-medium --------------------------------------
    n_media_for = {g: sum(1 for med in media if g in detected_on[med]) for g in mags}
    unique_mags = {g: [med for med in media if g in detected_on[med]][0]
                   for g in mags if n_media_for[g] == 1}
    with open(f"{OUT}/mag_unique_medium.tsv", "w") as fh:
        fh.write("genome_id\tunique_medium\tn_media_detected\t" + "\t".join(f"is_{g}" for g in GUILDS) + "\n")
        for g in sorted(unique_mags):
            gl = guilds.get(g, {k: 0 for k in GUILDS})
            fh.write(f"{g}\t{unique_mags[g]}\t1\t" + "\t".join(str(gl[k]) for k in GUILDS) + "\n")

    # ---- (4) CAZyme guild x medium -------------------------------------
    with open(f"{OUT}/cazyme_guild_by_medium.tsv", "w") as fh:
        fh.write("guild\tmedium\tn_guild_MAGs_total\tn_guild_MAGs_detected\tpct_guild_detected\t"
                 "mean_rpkm_libnorm_detected\tn_unique_to_this_medium\n")
        for gd in GUILDS:
            gset = [g for g in mags if guilds.get(g, {}).get(gd, 0) == 1]
            for med in media + ["RF"]:
                dset = detected_on[med] if med != "RF" else rf_detected
                dm = [g for g in gset if g in dset]
                sids = [s for (_, s, _, mm) in have if mm == med]
                vals = [rpkm_lib[g][s] for g in dm for s in sids if det(g, s)]
                uniq = sum(1 for g in dm if med != "RF" and n_media_for.get(g, 0) == 1 and unique_mags.get(g) == med)
                fh.write(f"{gd}\t{med}\t{len(gset)}\t{len(dm)}\t"
                         f"{100.0*len(dm)/len(gset) if gset else 0:.1f}\t"
                         f"{(sum(vals)/len(vals)) if vals else 0:.4g}\t{uniq}\n")

    # ---- (5) accumulation curve ----------------------------------------
    # Mean MAGs recovered vs number of media, over random media orderings.
    NPERM = 2000
    acc = {k: [] for k in range(1, len(media)+1)}
    for _ in range(NPERM):
        order = random.sample(media, len(media))
        seen = set()
        for k, med in enumerate(order, 1):
            seen |= detected_on[med]
            acc[k].append(len(seen))
    # greedy best-k panel
    greedy, gseen, gcurve = [], set(), []
    remaining = list(media)
    while remaining:
        best = max(remaining, key=lambda m: len(gseen | detected_on[m]))
        greedy.append(best); gseen |= detected_on[best]; gcurve.append(len(gseen))
        remaining.remove(best)
    with open(f"{OUT}/media_accumulation.tsv", "w") as fh:
        fh.write("n_media\tmean_MAGs\tsd_MAGs\tmin_MAGs\tmax_MAGs\tgreedy_MAGs\tgreedy_medium_added\n")
        for k in range(1, len(media)+1):
            v = acc[k]; mu = sum(v)/len(v)
            sd = math.sqrt(sum((x-mu)**2 for x in v)/len(v))
            fh.write(f"{k}\t{mu:.2f}\t{sd:.2f}\t{min(v)}\t{max(v)}\t{gcurve[k-1]}\t{greedy[k-1]}\n")

    total_cemg = set().union(*detected_on.values()) if media else set()
    panel_set = set().union(*(detected_on[m] for m in EXISTING_PANEL if m in detected_on))

    # ---- summary -------------------------------------------------------
    with open(f"{OUT}/p1_summary.txt", "w") as fh:
        w = lambda s: (fh.write(s+"\n"), print(s))
        w("=== PRIORITY 1 — per-plate read mapping (412-rep catalogue, covfrac>=0.5) ===")
        w(f"samples: {len(cemg)} CEMG plate libraries ({len(media)} media x {len(cows)} cows) + {len(rf)} RF")
        w(f"MAGs detected on >=1 CEMG plate: {len(total_cemg)}/{len(mags)}")
        w(f"MAGs detected in >=1 RF library : {len(rf_detected)}/{len(mags)}")
        w("")
        w("(a) N MAGs detected per medium (across cows, mean and range of per-cow counts)")
        w(f"{'medium':<14}{'union':>7}{'mean/cow':>10}{'min':>6}{'max':>6}")
        for med in sorted(media, key=lambda m: -len(detected_on[m])):
            v = [per_cow_med[(c, med)] for c in cows if (c, med) in per_cow_med]
            w(f"{med:<14}{len(detected_on[med]):>7}{sum(v)/len(v):>10.1f}{min(v):>6}{max(v):>6}")
        v = list(per_rf.values())
        w(f"{'RF':<14}{len(rf_detected):>7}{sum(v)/len(v):>10.1f}{min(v):>6}{max(v):>6}")
        w("")
        w(f"(b) MAGs detected on EXACTLY ONE medium: {len(unique_mags)}/{len(total_cemg)} "
          f"({100.0*len(unique_mags)/len(total_cemg) if total_cemg else 0:.1f}% of CEMG-detected)")
        bym = defaultdict(int)
        for g, med in unique_mags.items(): bym[med] += 1
        for med in sorted(bym, key=lambda m: -bym[m]):
            w(f"    {med:<14} {bym[med]}")
        w("    by guild:")
        for gd in GUILDS:
            n = sum(1 for g in unique_mags if guilds.get(g, {}).get(gd, 0) == 1)
            tot = sum(1 for g in mags if guilds.get(g, {}).get(gd, 0) == 1)
            w(f"    {gd:<18} {n} unique-medium of {tot} guild MAGs")
        w("")
        w("(c) accumulation: mean MAGs vs n media (random orderings) / greedy panel")
        for k in range(1, len(media)+1):
            mu = sum(acc[k])/len(acc[k])
            w(f"    {k:>2} media  random {mu:>7.1f}   greedy {gcurve[k-1]:>4}  (+{greedy[k-1]})")
        w("")
        w(f"(d) existing 3-media panel {'+'.join(EXISTING_PANEL)}: {len(panel_set)} MAGs "
          f"({100.0*len(panel_set)/len(total_cemg) if total_cemg else 0:.1f}% of all CEMG-detected)")
        w(f"    greedy best-3 = {'+'.join(greedy[:3])}: {gcurve[2]} MAGs "
          f"({100.0*gcurve[2]/len(total_cemg) if total_cemg else 0:.1f}%)")
        w("    guild coverage of the existing 3-media panel:")
        for gd in GUILDS:
            gset = [g for g in mags if guilds.get(g, {}).get(gd, 0) == 1]
            allg = [g for g in gset if g in total_cemg]
            pan  = [g for g in gset if g in panel_set]
            w(f"    {gd:<18} panel {len(pan):>4} / all-media {len(allg):>4} "
              f"({100.0*len(pan)/len(allg) if allg else 0:.1f}%)  of {len(gset)} guild MAGs")
    print("[p1] done", file=sys.stderr)

main()
