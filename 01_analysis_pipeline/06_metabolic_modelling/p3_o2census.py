"""Anaerobic-feasibility census of the initial CEMG gapseq models.

Three medium regimes, to separate two different failure modes:
  shipped     : the model's medium exactly as gapseq wrote it
  v2_trace    : anaerobic, acceptors closed, but sulfate + Fe3+ kept at trace (0.1)
                -- assimilable, not respirable. This is the real test.
  no_S_no_Fe  : acceptors closed AND sulfate/Fe3+ zeroed. Fails for any model whose
                biomass draws sulfate directly, which is most of them -- this is the
                biomass sulfate requirement, not an O2 artefact.
"""
import os; os.environ.setdefault("SYMPY_USE_CACHE", "no")
import re, csv, json, warnings, logging, multiprocessing as mp
warnings.filterwarnings("ignore"); logging.getLogger("cobra").setLevel(logging.ERROR)
import cobra; cobra.Configuration().solver = "glpk"

G = os.path.expandvars("${PROJECT_DIR}/results/annotation/gapseq")
MED = os.path.expandvars("${MEDIUM_DIR}/medium_anaerobic_v2.csv")
OUT = os.path.expandvars("${PROJECT_DIR}/coauthor_rev_2026-08/results")
EX = re.compile(r"^EX_(cpd\d+)_e0$")
ACC = {"cpd00007": "O2", "cpd00209": "nitrate", "cpd00075": "nitrite",
       "cpd00268": "TMAO", "cpd00714": "DMSO", "cpd00081": "thiosulfate"}
SFE = {"cpd00048": "sulfate", "cpd10516": "Fe3+"}
V2 = {r["compounds"]: float(r["maxFlux"]) for r in csv.DictReader(open(MED))}

def one(gid):
    try:
        m = cobra.io.read_sbml_model(f"{G}/{gid}/{gid}.xml")
    except Exception as e:
        return {"gid": gid, "err": str(e)[:100]}
    exs = {EX.match(r.id).group(1): r for r in m.reactions if EX.match(r.id)}
    o2_open = "cpd00007" in exs and exs["cpd00007"].lower_bound < 0
    res = {"gid": gid, "o2_open_shipped": bool(o2_open), "n_rxn": len(m.reactions)}
    res["mu_shipped"] = round(float(m.slim_optimize() or 0.0), 6)

    def set_v2(sfe_trace):
        for r in exs.values():
            r.lower_bound = 0.0; r.upper_bound = 1000.0
        for cpd, cap in V2.items():
            if cpd in ACC or cpd not in exs:
                continue
            if cpd in SFE:
                r_cap = cap if sfe_trace else 0.0
            else:
                r_cap = cap
            exs[cpd].lower_bound = -r_cap

    for tag, sfe in (("v2_trace", True), ("no_S_no_Fe", False)):
        with m:
            set_v2(sfe)
            res[f"mu_{tag}"] = round(float(m.slim_optimize() or 0.0), 6)
    return res

gids = sorted(os.listdir(G))
with mp.Pool(6) as p:
    res = list(p.imap_unordered(one, gids, chunksize=2))
json.dump(res, open(f"{OUT}/p3_anaerobic_feasibility_census.json", "w"))
ok = [r for r in res if "err" not in r]
g = lambda k: sum(1 for r in ok if r.get(k, 0) > 1e-6)
print(f"models: {len(ok)}  errors: {len(res)-len(ok)}")
print(f"O2 open in gapseq's shipped medium : {sum(1 for r in ok if r['o2_open_shipped'])} / {len(ok)}")
print(f"grow on shipped medium             : {g('mu_shipped')}")
print(f"grow on v2 anaerobic (S/Fe trace)  : {g('mu_v2_trace')}")
print(f"grow with S+Fe also zeroed         : {g('mu_no_S_no_Fe')}")
lost = [r for r in ok if r["mu_shipped"] > 1e-6 and r.get("mu_v2_trace", 0) <= 1e-6]
print(f"LOSE growth going anaerobic (v2)   : {len(lost)}")
print(f"   of those, O2 was open in shipped: {sum(1 for r in lost if r['o2_open_shipped'])}")
