#!/usr/bin/env python3
"""In-silico fermentative capacity of the 412 CEMG MAGs (gapseq GEMs). Results are predicted capacity, not measured
production.

Confidence tiering: gapseq draft models lack biomass-essential reactions and do not grow, so draft vs gap-filled
concordance carries no information. Instead, flux dependence on gap-filled reactions is measured per secreted
product: each product's exchange flux is maximised twice, once in the frozen gap-filled model and once with every
gap-filled reaction clamped to zero. A product that still carries flux with gap-filling blocked is
EVIDENCE-SUPPORTED; one that does not is GAPFILL-DEPENDENT and labelled low-confidence.

Two model variants per MAG, both written by gapseq and FROZEN here (no per-condition gap-filling, which would be
circular):
    M-evid  <gid>-draft.xml   no gap-filling, genomic evidence only
    M-gap   <gid>.xml         gapseq's gap-filled model
Every condition changes EXCHANGE BOUNDS only.

Implementation notes:
  * SYMPY_USE_CACHE=no before any sympy import, else the 2nd model in a worker
    dies with ContainerAlreadyContains: EX_cpd11416_c0.
  * gapseq compartments are e0/c0/p0, which cobra's external-compartment
    heuristic cannot identify -- model.exchanges sweeps in the biomass drain
    EX_cpd11416_c0 and the DM_ reactions. Match EX_cpd<digits>_e0 by regex instead.
  * The medium must be anaerobic AND acceptor-free (no O2, sulfate, nitrate,
    nitrite, Fe3+, fumarate, TMAO, DMSO, thiosulfate) or genomes respire instead
    of fermenting. Sulfur stays available reduced (H2S/cysteine): removing sulfate
    outright breaks biomass for models whose biomass draws sulfate directly.
"""
import os
os.environ.setdefault("SYMPY_USE_CACHE", "no")

import csv, json, re, sys, warnings, logging, multiprocessing as mp, traceback
warnings.filterwarnings("ignore")
logging.getLogger("cobra").setLevel(logging.ERROR)
import cobra
from cobra.flux_analysis import pfba, flux_variability_analysis
cobra.Configuration().solver = "glpk"

BASE = os.path.expandvars("${PROJECT_DIR}")
WORK = f"{BASE}/coauthor_rev_2026-08"
GAPSEQ = f"{BASE}/results/annotation/gapseq"
MEDIUM = os.path.expandvars("${MEDIUM_DIR}/medium_anaerobic_v2.csv")
REFILL = f"{WORK}/p3_models_anaerobic"
ROLES  = os.path.expandvars("${MEDIUM_DIR}/medium_def_anaerobic.tsv")

EX_RE = re.compile(r"^EX_(cpd\d+)_e0$")
GROWTH_EPS, FLUX_EPS = 1e-6, 1e-6
CARBON_BUDGET = 60.0            # mmol C /gDW/h == 10 mmol hexose-equivalent

PRODUCTS = {  # cpd -> (label, n_carbon)
    "cpd00029": ("acetate", 2), "cpd00141": ("propionate", 3),
    "cpd00211": ("butyrate", 4), "cpd00159": ("L_lactate", 3),
    "cpd00221": ("D_lactate", 3), "cpd00047": ("formate", 1),
    "cpd00036": ("succinate", 4), "cpd00363": ("ethanol", 2),
    "cpd11640": ("H2", 0),
}
CO2, H2 = "cpd00011", "cpd11640"
# Terminal electron acceptors that must stay closed. Sulfate (cpd00048) and Fe3+
# (cpd10516) are deliberately not listed here: medium_anaerobic_v2 keeps both at a
# TRACE cap (0.1), enough to assimilate but not to respire. Excluding them outright
# breaks biomass for every model whose biomass draws sulfate directly.
ACCEPTORS = {"cpd00007", "cpd00209", "cpd00075", "cpd00268", "cpd00714", "cpd00081"}
# v2 carries these four sugars as its generic gap-fill carbon; each FBA condition
# supplies its own carbon, so they are stripped from the base medium.
GAPFILL_CARBON = {"cpd00027", "cpd00154", "cpd00224", "cpd00158"}

CARBONS = {  # cpd -> (label, n_carbon, cazy_gate or None)
    "cpd00027": ("glucose", 6, None),
    "cpd00158": ("cellobiose", 12, "cellulolytic"),
    "cpd00154": ("xylose", 5, None),
    "cpd00224": ("arabinose", 5, None),
    "cpd00280": ("galacturonate", 6, None),
    "cpd00396": ("rhamnose", 6, None),
    "cpd00108": ("galactose", 6, None),
    "cpd00179": ("maltose", 12, "amylolytic"),
    "cpd11976": ("maltodextrin", 36, "amylolytic"),
    "cpd00100": ("glycerol", 3, None),
    "cpd00159": ("L_lactate", 3, None),
    "cpd00036": ("succinate", 4, None),
    "cpd00363": ("ethanol", 2, None),
}
# Condition -> carbon cpds. The base medium is split so the negative control is a
# real one:
#   mineral_only  minerals + vitamins + CO2 only. No amino acids, no pyruvate, no
#                 organic acids. This is the "must not grow" medium-leak test.
#   base_AA       + the defined amino acids at their trace cap. This is the working
#                 base every carbohydrate condition sits on, and it GROWS for many
#                 organisms -- rumen fluid genuinely contains peptides and amino
#                 acids, and withholding them causes spurious no-growth in auxotrophs
#                 (the same failure mode as for BCVFAs). Its growth is
#                 the BASELINE that a carbohydrate condition must exceed before the
#                 carbon source can be credited.
#   protein_only  base_AA with the amino-acid caps raised 10x, no carbohydrate.
CONDITIONS = {
    "mineral_only":     [],
    "base_AA":          [],
    "cellobiose_glucose": ["cpd00158", "cpd00027"],
    "xylose_arabinose": ["cpd00154", "cpd00224"],
    "pectin_sugars":    ["cpd00280", "cpd00396", "cpd00108"],
    "maltose_dextrin":  ["cpd00179", "cpd11976"],
    "mixed":            ["cpd00158", "cpd00027", "cpd00154", "cpd00224",
                         "cpd00280", "cpd00396", "cpd00108", "cpd00179"],
    "protein_only":     [],
    "xf_lactate":       ["cpd00159"],
    "xf_succinate":     ["cpd00036"],
    "xf_glycerol":      ["cpd00100"],
    "xf_ethanol":       ["cpd00363"],
}
NO_AA = {"mineral_only"}          # amino acids withheld
BOOST_AA = {"protein_only"}       # amino acids raised 10x
AA_CPDS = None   # filled from the medium table (role SUPPLEMENT, carbon-bearing)


def load_medium():
    """Split the gap-fill medium into a mineral/vitamin core and the organic
    (amino-acid) supplement, so `mineral_only` is a genuine carbon-free control.

    Vitamins stay in the mineral core: they are carbon-bearing but supplied at 0.1
    and are cofactors, and withholding them would manufacture auxotrophy. If the
    mineral_only control still grows, that is reported rather than hidden.
    """
    role, ncarb = {}, {}
    with open(ROLES) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            role[r["cpd"]] = r["role"]
            ncarb[r["cpd"]] = int(r["n_carbon"] or 0)
    VITAMINS = {"cpd00305", "cpd00220", "cpd00644", "cpd00393", "cpd00104",
                "cpd00218", "cpd00028", "cpd11574"}
    mineral, aas = {}, {}
    with open(MEDIUM) as fh:
        for r in csv.DictReader(fh):
            cpd, cap = r["compounds"], float(r["maxFlux"])
            if cpd in ACCEPTORS or cpd in GAPFILL_CARBON:
                continue
            if role.get(cpd) == "SUPPLEMENT" and ncarb.get(cpd, 0) > 0 and cpd not in VITAMINS:
                aas[cpd] = cap            # amino acids, pyruvate, gallate, chorismate
            else:
                mineral[cpd] = cap
    return mineral, aas


def ext_ex(model):
    return {EX_RE.match(r.id).group(1): r for r in model.reactions if EX_RE.match(r.id)}


def get_obj(model):
    try:
        o = [r.id for r in model.reactions if r.objective_coefficient != 0]
        if o:
            return o[0]
    except Exception:
        pass
    for cand in ("bio1", "Growth", "biomass"):
        if cand in model.reactions:
            return cand
    return None


def apply_medium(exs, mineral, aas, carbons, aa_mode="normal", h2_open=True):
    """Close every exchange, then open exactly the intended inputs.
    aa_mode: "none" (mineral_only), "normal", or "boost" (protein_only)."""
    for r in exs.values():
        r.lower_bound = 0.0
        r.upper_bound = 1000.0
    for cpd, cap in mineral.items():
        if cpd in exs:
            exs[cpd].lower_bound = -cap
    if aa_mode != "none":
        mult = 10.0 if aa_mode == "boost" else 1.0
        for cpd, cap in aas.items():
            if cpd in exs:
                exs[cpd].lower_bound = -cap * mult
    for cpd, cap in carbons.items():
        if cpd in exs:
            exs[cpd].lower_bound = -cap
    if H2 in exs:
        exs[H2].upper_bound = 1000.0 if h2_open else 0.1


def atp_from_nothing(model, exs, obj_id):
    """Close ALL exchanges; anything the objective can still make is a
    thermodynamically impossible free-energy generator."""
    with model:
        for r in exs.values():
            r.lower_bound = 0.0
        model.objective = obj_id
        try:
            return float(model.slim_optimize() or 0.0)
        except Exception:
            return float("nan")


def run_one(args):
    gid, variant = args
    path = (f"{REFILL}/{gid}/{gid}.xml" if variant == "M-gap"
            else f"{REFILL}/{gid}/{gid}-draft.xml")
    out = {"genome_id": gid, "variant": variant}
    try:
        model = cobra.io.read_sbml_model(path)
    except Exception as e:
        out["error"] = f"load: {e}"
        return out
    exs = ext_ex(model)
    obj = get_obj(model)
    out["n_reactions"] = len(model.reactions)
    out["n_metabolites"] = len(model.metabolites)
    out["n_exchanges"] = len(exs)
    out["objective"] = obj
    if obj is None:
        out["error"] = "no objective"
        return out

    # ---- QC ------------------------------------------------------------
    try:
        imb = model.check_mass_balance()
        out["n_imbalanced_reactions"] = len(imb)
    except Exception:
        out["n_imbalanced_reactions"] = None
    out["atp_from_nothing"] = atp_from_nothing(model, exs, obj)
    out["qc_pass_atp"] = bool(out["atp_from_nothing"] is not None
                              and out["atp_from_nothing"] == out["atp_from_nothing"]
                              and abs(out["atp_from_nothing"]) < GROWTH_EPS)

    # which of the specified medium components this model can actually take up
    allmed = set(BASE_MED) | set(AA_CPDS)
    out["medium_components_available"] = sorted(allmed & set(exs))
    out["medium_components_absent"] = sorted(allmed - set(exs))

    # Reactions added by gap-filling = gap-filled model minus its own draft.
    gapfilled = set()
    if variant == "M-gap":
        dpath = f"{REFILL}/{gid}/{gid}-draft.xml"
        if os.path.exists(dpath):
            try:
                draft = cobra.io.read_sbml_model(dpath)
                gapfilled = {r.id for r in model.reactions} - {r.id for r in draft.reactions}
                del draft
            except Exception as e:
                out["gapfill_set_error"] = str(e)[:100]
    out["n_gapfilled_reactions"] = len(gapfilled)
    out["gapfilled_reactions"] = sorted(gapfilled)   # reported per MAG

    guilds = GUILDS.get(gid, {})
    conds = {}
    # M-evid never grows on any condition (gapseq drafts lack biomass-essential
    # reactions), so its condition sweep is pure waste -- keep it for the QC table
    # (reaction/exchange counts, ATP-from-nothing) and stop there.
    if variant == "M-evid":
        out["conditions"] = {}
        out["note"] = "M-evid: QC only; gapseq drafts do not grow on any condition"
        return out
    for cname, cpds in CONDITIONS.items():
        gated_out = []
        carbons = {}
        for cpd in cpds:
            label, ncarb, gate = CARBONS[cpd]
            if gate and not guilds.get(gate, 0):
                gated_out.append(label)       # CAZyme gate: no complement, no uptake
                continue
            if cpd not in exs:
                continue
            carbons[cpd] = CARBON_BUDGET / max(ncarb, 1)
        rec = {"carbons_supplied": [CARBONS[c][0] for c in carbons],
               "cazyme_gated_out": gated_out}
        for regime, h2open in (("H2_open", True), ("H2_constrained", False)):
            with model:
                aa_mode = ("none" if cname in NO_AA else
                           "boost" if cname in BOOST_AA else "normal")
                apply_medium(exs, BASE_MED, AA_CPDS, carbons,
                             aa_mode=aa_mode, h2_open=h2open)
                model.objective = obj
                try:
                    g = float(model.slim_optimize() or 0.0)
                except Exception:
                    g = 0.0
                if g != g:
                    g = 0.0
                r2 = {"growth": g, "grows": bool(g > GROWTH_EPS)}
                if g > GROWTH_EPS:
                    try:
                        sol = pfba(model)
                        r2["products"] = {
                            PRODUCTS[c][0]: round(float(sol.fluxes.get(f"EX_{c}_e0", 0.0)), 6)
                            for c in PRODUCTS if c in exs}
                    except Exception:
                        r2["products"] = None
                    # FVA at 90% of optimal on the product exchanges: report RANGES,
                    # never a single vertex of a degenerate optimum.
                    try:
                        rxns = [exs[c] for c in PRODUCTS if c in exs]
                        fv = flux_variability_analysis(model, reaction_list=rxns,
                                                       fraction_of_optimum=0.90)
                        r2["fva90"] = {PRODUCTS[EX_RE.match(i).group(1)][0]:
                                       [round(float(fv.minimum[i]), 6), round(float(fv.maximum[i]), 6)]
                                       for i in fv.index}
                    except Exception:
                        r2["fva90"] = None
                rec[regime] = r2
        conds[cname] = rec
    out["conditions"] = conds

    # Per-product gap-fill dependence, on the mixed-carbon medium: maximise each
    # product's exchange with biomass not forced, with and without gap-filled
    # reactions available. Biomass is not required because blocking gap-filled
    # reactions usually kills growth outright -- that would confound "this product
    # needs gap-filling" with "this model needs gap-filling to grow at all".
    dep = {}
    mixed = {}
    for cpd in CONDITIONS["mixed"]:
        label, ncarb, gate = CARBONS[cpd]
        if gate and not guilds.get(gate, 0):
            continue
        if cpd in exs:
            mixed[cpd] = CARBON_BUDGET / max(ncarb, 1)
    for cpd, (label, _) in PRODUCTS.items():
        if cpd not in exs:
            continue
        vals = []
        for block in (False, True):
            with model:
                apply_medium(exs, BASE_MED, AA_CPDS, mixed, aa_mode="normal", h2_open=True)
                if block:
                    for rid in gapfilled:
                        if rid in model.reactions:
                            model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
                model.objective = exs[cpd].id
                try:
                    v = float(model.slim_optimize() or 0.0)
                except Exception:
                    v = 0.0
                vals.append(0.0 if v != v else v)
        full, noflux = vals
        dep[label] = {
            "max_flux_full": round(full, 6),
            "max_flux_gapfill_blocked": round(noflux, 6),
            "evidence_supported": bool(noflux > FLUX_EPS),
            "gapfill_dependent": bool(full > FLUX_EPS and noflux <= FLUX_EPS),
        }
    out["product_gapfill_dependence"] = dep
    return out


def init(base_med, guilds, aa):
    global BASE_MED, GUILDS, AA_CPDS
    BASE_MED, GUILDS, AA_CPDS = base_med, guilds, aa   # mineral core, guilds, AA caps


def main():
    manifest, outdir, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(outdir, exist_ok=True)
    base_med, aas = load_medium()  # mineral core, amino-acid supplement
    guilds = {}
    with open(f"{WORK}/results/mag_fibre_guilds.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            guilds[r["genome_id"]] = {g: int(r[f"is_{g}"]) for g in
                                      ("cellulolytic", "hemicellulolytic", "pectinolytic", "amylolytic")}
    jobs = []
    with open(manifest) as fh:
        for line in fh:
            gid = line.strip()
            if not gid:
                continue
            for v in ("M-evid", "M-gap"):
                tag = f"{gid}__{v}"
                if (not os.path.exists(f"{outdir}/{tag}.json")
                    and os.path.exists(f"{REFILL}/{gid}/.done")):
                    jobs.append((gid, v))
    print(f"[p3] {len(jobs)} model-runs pending, {nproc} procs", file=sys.stderr, flush=True)
    init(base_med, guilds, aas)
    with mp.Pool(nproc, initializer=init, initargs=(base_med, guilds, aas)) as pool:
        for i, res in enumerate(pool.imap_unordered(run_one, jobs, chunksize=1), 1):
            tag = f"{res['genome_id']}__{res['variant']}"
            with open(f"{outdir}/{tag}.json", "w") as fh:
                json.dump(res, fh)
            if i % 25 == 0:
                print(f"[p3] {i}/{len(jobs)}", file=sys.stderr, flush=True)
    print("[p3] done", file=sys.stderr)


if __name__ == "__main__":
    main()
