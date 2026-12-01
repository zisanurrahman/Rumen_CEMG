#!/usr/bin/env python3
"""FBA aggregation: model QC, capability matrix, validation, adjudication.

Reads the per-model JSONs from p3_fba_worker.py and emits:
  p3_model_qc.tsv                     model-QC table (both variants)
  p3_capability_matrix.tsv            MAG x condition growth/flux, FVA bounds, gapfill flag
  p3_validation_confusion.tsv         predicted vs documented product spectra
  p3_propionate_butyrate_adjudication.txt
  p3_summary.txt
"""
import os, sys, csv, json, glob
from collections import defaultdict, Counter

BASE = os.path.expandvars("${PROJECT_DIR}")
WORK = f"{BASE}/coauthor_rev_2026-08"
FBA  = f"{WORK}/p3_fba"
OUT  = f"{WORK}/results"

# Documented product spectra for rumen taxa present in the 412. Fibrobacter and
# Ruminococcus, named as validation anchors, are absent from this catalogue and cannot be tested.
EXPECTED = {
    "Butyrivibrio":       {"butyrate"},
    "Pseudobutyrivibrio": {"butyrate"},
    "Roseburia":          {"butyrate"},
    "Selenomonas_A":      {"propionate"},
    "Selenomonas_C":      {"propionate"},
    "Succiniclasticum":   {"propionate"},
    "Succinivibrio":      {"succinate", "acetate"},
    "Prevotella":         {"succinate", "acetate"},
    "Streptococcus":      {"L_lactate", "D_lactate"},
    "Megasphaera":        {"butyrate", "propionate"},
    "Bifidobacterium":    {"acetate", "L_lactate"},
    "Lactobacillus":      {"L_lactate", "D_lactate"},
    "Limosilactobacillus":{"L_lactate", "D_lactate"},
    "Lacticaseibacillus": {"L_lactate", "D_lactate"},
    "Ligilactobacillus":  {"L_lactate", "D_lactate"},
}
PRODUCTS = ["acetate", "propionate", "butyrate", "L_lactate", "D_lactate",
            "formate", "succinate", "ethanol", "H2"]
FLUX_EPS = 1e-6



# ---- gap-fill dependence, GRADED -------------------------------------------
# A binary "still carries any flux with gap-filling blocked" is far too generous:
# one smoke-test MAG retained 0.300 of 69.613 units of propionate flux (0.4%) and
# would have been labelled evidence-supported. Grade by the retained fraction.
def grade_dependence(v):
    full = float(v.get("max_flux_full", 0.0) or 0.0)
    blocked = float(v.get("max_flux_gapfill_blocked", 0.0) or 0.0)
    if full <= 1e-6:
        return "not_producible", 0.0
    frac = blocked / full
    if blocked <= 1e-6:
        return "gapfill_dependent", 0.0
    if frac >= 0.50:
        return "evidence_strong", frac
    if frac >= 0.05:
        return "evidence_partial", frac
    return "evidence_marginal", frac


def load_tax():
    t = {}
    with open(f"{BASE}/results/catalog/gtdbtk_final/gtdbtk_412_tax_compact.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            t[r["genome"]] = r
    return t


def load_master():
    m = {}
    with open(f"{BASE}/results/catalog/RumenCEMG_412reps_master.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            m[r["genome_id"]] = r
    return m


def load_markers():
    g = {}
    with open(f"{BASE}/results/annotation/combined/mpc_rumen_guilds_per_genome.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g[r["genome_id"]] = r
    return g


def main():
    files = sorted(glob.glob(f"{FBA}/*.json"))
    if not files:
        sys.exit("[p3] no FBA output yet")
    tax, mast, mark = load_tax(), load_master(), load_markers()
    data = defaultdict(dict)
    for f in files:
        d = json.load(open(f))
        data[d["genome_id"]][d["variant"]] = d
    print(f"[p3] {len(data)} genomes, {len(files)} model-runs", file=sys.stderr)

    # ---- model QC ------------------------------------------------------
    with open(f"{OUT}/p3_model_qc.tsv", "w") as fh:
        fh.write("genome_id\tvariant\tn_reactions\tn_metabolites\tn_exchanges\tobjective\t"
                 "atp_from_nothing\tqc_pass_atp\tn_imbalanced_reactions\t"
                 "n_medium_components_absent\tmedium_components_absent\tcheckm2_completeness\t"
                 "checkm2_contamination\tmimag_tier\terror\n")
        for gid in sorted(data):
            for v in ("M-evid", "M-gap"):
                d = data[gid].get(v)
                if not d:
                    continue
                m = mast.get(gid, {})
                absent = d.get("medium_components_absent", []) or []
                fh.write("\t".join(str(x) for x in [
                    gid, v, d.get("n_reactions"), d.get("n_metabolites"), d.get("n_exchanges"),
                    d.get("objective"), d.get("atp_from_nothing"), d.get("qc_pass_atp"),
                    d.get("n_imbalanced_reactions"), len(absent), ",".join(absent),
                    m.get("checkm2_completeness"), m.get("checkm2_contamination"),
                    m.get("mimag_tier"), d.get("error", "")]) + "\n")

    # ---- capability matrix ---------------------------------------------
    with open(f"{OUT}/p3_capability_matrix.tsv", "w") as fh:
        hdr = ["genome_id", "variant", "condition", "h2_regime", "carbons_supplied",
               "cazyme_gated_out", "growth", "grows"]
        for p in PRODUCTS:
            hdr += [f"{p}_pfba", f"{p}_fva90_min", f"{p}_fva90_max"]
        fh.write("\t".join(hdr) + "\n")
        for gid in sorted(data):
            for v in ("M-evid", "M-gap"):
                d = data[gid].get(v)
                if not d or not d.get("conditions"):
                    continue
                for cond, rec in d["conditions"].items():
                    for regime in ("H2_open", "H2_constrained"):
                        r = rec.get(regime) or {}
                        row = [gid, v, cond, regime,
                               ",".join(rec.get("carbons_supplied", [])),
                               ",".join(rec.get("cazyme_gated_out", [])),
                               r.get("growth", 0), r.get("grows", False)]
                        prod = r.get("products") or {}
                        fva = r.get("fva90") or {}
                        for p in PRODUCTS:
                            row += [prod.get(p, ""),
                                    (fva.get(p) or ["", ""])[0],
                                    (fva.get(p) or ["", ""])[1]]
                        fh.write("\t".join(str(x) for x in row) + "\n")

    # ---- capability call: can a product carry flux in ANY condition? ----
    def can_make(gid, variant, prod):
        d = data[gid].get(variant)
        if not d or not d.get("conditions"):
            return None
        for cond, rec in d["conditions"].items():
            if cond == "mineral_only":
                continue
            for regime in ("H2_open", "H2_constrained"):
                r = rec.get(regime) or {}
                if not r.get("grows"):
                    continue
                fva = (r.get("fva90") or {}).get(prod)
                if fva and fva[1] > FLUX_EPS:
                    return True
                pf = (r.get("products") or {}).get(prod)
                if pf is not None and pf > FLUX_EPS:
                    return True
        return False

    def dependence(gid, prod):
        d = data[gid].get("M-gap") or {}
        v = (d.get("product_gapfill_dependence") or {}).get(prod)
        return grade_dependence(v) if v else ("no_exchange", 0.0)

    with open(f"{OUT}/p3_gapfill_dependence.tsv", "w") as fh:
        fh.write("genome_id\tproduct\tmax_flux_full\tmax_flux_gapfill_blocked\t"
                 "retained_fraction\tgrade\tn_gapfilled_reactions\n")
        for gid in sorted(data):
            d = data[gid].get("M-gap") or {}
            ng = d.get("n_gapfilled_reactions", "")
            for prod, v in (d.get("product_gapfill_dependence") or {}).items():
                g, frac = grade_dependence(v)
                fh.write(f"{gid}\t{prod}\t{v.get('max_flux_full')}\t"
                         f"{v.get('max_flux_gapfill_blocked')}\t{frac:.4f}\t{g}\t{ng}\n")

    # ---- substrate breadth, baseline-corrected --------------------------
    CARB_CONDS = ["cellobiose_glucose", "xylose_arabinose", "pectin_sugars",
                  "maltose_dextrin", "mixed", "protein_only",
                  "xf_lactate", "xf_succinate", "xf_glycerol", "xf_ethanol"]
    GAIN_EPS = 1e-4

    def baseline(gid, variant, regime="H2_open"):
        d = data[gid].get(variant) or {}
        r = ((d.get("conditions") or {}).get("base_AA") or {}).get(regime) or {}
        return float(r.get("growth", 0.0) or 0.0)

    def uses_substrate(gid, variant, cond, regime="H2_open"):
        d = data[gid].get(variant) or {}
        r = ((d.get("conditions") or {}).get(cond) or {}).get(regime) or {}
        if not r.get("grows"):
            return False
        return float(r.get("growth", 0.0) or 0.0) > baseline(gid, variant, regime) + GAIN_EPS

    with open(f"{OUT}/p3_substrate_breadth.tsv", "w") as fh:
        fh.write("genome_id\tvariant\tbaseline_growth_base_AA\tn_substrates_used\t"
                 + "\t".join(CARB_CONDS) + "\n")
        for gid in sorted(data):
            for v in ("M-evid", "M-gap"):
                if v not in data[gid]:
                    continue
                calls = [uses_substrate(gid, v, c) for c in CARB_CONDS]
                fh.write(f"{gid}\t{v}\t{baseline(gid, v):.6f}\t{sum(calls)}\t"
                         + "\t".join("1" if c else "0" for c in calls) + "\n")

    # ---- negative control ----------------------------------------------
    bad_ctrl = []
    for gid in data:
        for v in ("M-evid", "M-gap"):
            d = data[gid].get(v)
            if not d or not d.get("conditions"):
                continue
            r = (d["conditions"].get("mineral_only") or {}).get("H2_open") or {}
            if r.get("grows"):
                bad_ctrl.append((gid, v, r.get("growth")))

    # ---- propionate / butyrate adjudication -----------------------------
    cemg = [g for g in data if mast.get(g, {}).get("origin") == "CEMG"]
    lines = []
    lines.append("=== PRIORITY 3 payoff (ii): adjudicating the low propionate / butyrate module counts ===")
    lines.append("")
    lines.append("Published marker basis (gapseq AND DRAM module completeness >= 0.8, CEMG-origin MAGs only):")
    lines.append("    propionate 17 / 366    butyrate 35 / 366    acetate 245 / 366")
    lines.append("(reproduced exactly from mpc_rumen_guilds_per_genome.tsv; the 412 also contain 46 RF-origin")
    lines.append(" MAGs, which add propionate 0 / butyrate 3.)")
    lines.append("")
    for prod in ("acetate", "propionate", "butyrate"):
        calls = [can_make(g, "M-gap", prod) for g in cemg]
        n = sum(1 for c in calls if c is True)
        assessable = sum(1 for c in calls if c is not None)
        lines.append(f"  {prod:<11} FBA flux-capable: {n:>4} / {assessable} assessable CEMG-origin MAGs")
        from collections import Counter as _C
        tier = _C(dependence(g, prod)[0] for g in cemg)
        for t in ("evidence_strong", "evidence_partial", "evidence_marginal",
                  "gapfill_dependent", "not_producible", "no_exchange"):
            if tier.get(t):
                lines.append(f"      {t:<20} {tier[t]:>4}")
        lines.append(f"      -> defensible count (evidence_strong + evidence_partial): "
                     f"{tier.get('evidence_strong',0) + tier.get('evidence_partial',0)}")
        lines.append("")

    with open(f"{OUT}/p3_propionate_butyrate_adjudication.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")

    # ---- validation confusion matrix ------------------------------------
    rows, tp = [], Counter()
    for gid in sorted(data):
        genus = tax.get(gid, {}).get("genus", "")
        if genus not in EXPECTED:
            continue
        exp = EXPECTED[genus]
        pred = {p for p in PRODUCTS if can_make(gid, "M-gap", p)}
        for p in sorted(exp):
            key = "TP" if p in pred else "FN"
            tp[key] += 1
        for p in pred - exp:
            if p in ("acetate", "formate", "H2"):     # near-universal, not diagnostic
                continue
            tp["FP"] += 1
        rows.append({"genome_id": gid, "genus": genus,
                     "expected": ";".join(sorted(exp)),
                     "predicted": ";".join(sorted(pred)),
                     "expected_recovered": ";".join(sorted(exp & pred)),
                     "expected_missed": ";".join(sorted(exp - pred))})
    if rows:
        with open(f"{OUT}/p3_validation_confusion.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)

    with open(f"{OUT}/p3_summary.txt", "w") as fh:
        w = lambda s: (fh.write(s + "\n"), print(s))
        w("=== PRIORITY 3 — in-silico fermentative CAPACITY (predicted; never 'produces') ===")
        w(f"genomes with FBA output: {len(data)} / 412")
        qc = [data[g][v] for g in data for v in data[g] if data[g][v].get("qc_pass_atp") is not None]
        w(f"ATP-from-nothing test passed: {sum(1 for d in qc if d['qc_pass_atp'])} / {len(qc)} model-runs")
        w(f"mineral-only negative control GREW (must be 0): {len(bad_ctrl)}")
        bl = [baseline(g, "M-gap") for g in data if "M-gap" in data[g]]
        blg = [x for x in bl if x > 1e-6]
        w(f"amino-acid baseline (base_AA) grows in {len(blg)}/{len(bl)} M-gap models "
          f"(median mu {sorted(blg)[len(blg)//2]:.4f})" if blg else
          f"amino-acid baseline (base_AA) grows in 0/{len(bl)} M-gap models")
        w("   -> substrate breadth is scored as growth ABOVE this baseline, not growth > 0")
        if bad_ctrl:
            w(f"    OFFENDERS (first 10): {bad_ctrl[:10]}")
            w("    -> the medium is leaking carbon; capability calls are NOT trustworthy until fixed")
        w("")
        w(f"validation set: {len(rows)} MAGs in {len(set(r['genus'] for r in rows))} documented genera")
        w(f"    TP {tp['TP']}  FN {tp['FN']}  FP(non-universal) {tp['FP']}")
        if tp['TP'] + tp['FN']:
            rec = tp['TP'] / (tp['TP'] + tp['FN'])
            w(f"    recall on documented products: {rec:.3f}")
            w(f"    GO/NO-GO: {'PASS' if rec >= 0.6 else 'FAIL — do not report the FBA'}")
        w("")
        w("NOTE: Fibrobacter and Ruminococcus, named as validation anchors in the analysis plan,")
        w("      are ABSENT from the 412-rep catalogue and could not be tested.")
    print("[p3] done", file=sys.stderr)


main()
