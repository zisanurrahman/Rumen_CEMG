#!/usr/bin/env python3
"""Outputs from the route call table (vfa_calls_v15_routes.tsv):
  1. genus sanity controls (expected positives), with the missing steps of every uncalled genome
  2. Table S5 (per-genome table) with Acetate/Propionate/Butyrate replaced by the route calls and a 'VFA routes' column added
  3. Fig S6: the three panels (counts, %, fibre substrates), VFA bars from the route calls
  4. Fig 6E basis: propionate share in the 134 HQ GUNC-pass CEMG genomes, marker-complete (route rule) vs FBA-defensible
  5. old keyword rule vs route rule per genome
Run from the project root. Arguments: --calls --steps --old --tableS6 --hyddb --fba_grade --fba_dep --out_tables --out_figs
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
for x in ('calls', 'steps', 'old', 'tableS6', 'hyddb', 'fba_grade', 'fba_dep', 'out_tables', 'out_figs'):
    ap.add_argument('--' + x, required=True)
ap.add_argument('--fig_name', default='FigS7_v15_final')
a = ap.parse_args()
os.makedirs(a.out_tables, exist_ok=True); os.makedirs(a.out_figs, exist_ok=True)
C = pd.read_csv(a.calls, sep='\t', index_col='genome_id', keep_default_na=False)
assert len(C) == 412 and C.index.is_unique
for p in ('acetate', 'propionate', 'butyrate'):
    for col in (p, f'{p}_kofam_only'):
        C[col] = C[col].astype(str).map({'True': True, 'False': False}); assert C[col].notna().all()
C['HQ134'] = C['HQ134'].astype(str).map({'True': True, 'False': False})
ST = pd.read_csv(a.steps, sep='\t', keep_default_na=False)
ROUTES = [('acetate', 'pta_ackA'), ('propionate', 'succinate'), ('propionate', 'acrylate'), ('propionate', 'propanediol'),
          ('butyrate', 'ptb_buk'), ('butyrate', 'but')]

# 1. controls -------------------------------------------------------------------------------------------------
EXPECT = [('Selenomonas', 'propionate', None), ('Veillonella', 'propionate', None), ('Succiniclasticum', 'propionate', None),
          ('Anaerovibrio', 'propionate', None), ('Megasphaera', 'propionate', 'acrylate'), ('Megasphaera', 'butyrate', None),
          ('Butyrivibrio', 'butyrate', None), ('Pseudobutyrivibrio', 'butyrate', None), ('Roseburia', 'butyrate', None)]
C['genus_base'] = C.genus.str.replace(r'_[A-Z]+$', '', regex=True)
rows = []
for gen, prod, rt in EXPECT:
    idx = C.index[C.genus_base == gen]
    col = prod if rt is None else f'{prod}__{rt}__complete'
    called = C.loc[idx, col].astype(str).eq('True') if len(idx) else pd.Series(dtype=bool)
    rts = [r for (p, r) in ROUTES if p == prod and (rt is None or r == rt)]
    miss = []
    for g in idx:
        if called[g]: continue
        miss.append(g + ' [' + ' | '.join(f'{r}: missing {C.at[g, f"{prod}__{r}__missing_steps"]}' for r in rts) + ']')
    rows.append({'genus': gen, 'genera_in_catalogue': ';'.join(sorted(C.loc[idx, 'genus'].unique())), 'product': prod,
                 'route': rt or 'any', 'n_genomes': len(idx), 'n_called': int(called.sum()),
                 'n_called_HQ134': int((called & C.loc[idx, 'HQ134']).sum()) if len(idx) else 0,
                 'n_HQ134': int(C.loc[idx, 'HQ134'].sum()) if len(idx) else 0,
                 'n_called_kofam_only': int(C.loc[idx, f'{prod}_kofam_only' if rt is None else f'{prod}__{rt}__complete_kofam_only'].astype(str).eq('True').sum()) if len(idx) else 0,
                 'called_routes': ';'.join(sorted({x for g in idx for x in C.at[g, f'{prod}_routes'].split(';') if x})),
                 'uncalled_genomes_and_missing_steps': '; '.join(miss)})
ctrl = pd.DataFrame(rows); ctrl.to_csv(f'{a.out_tables}/C3_genus_controls.tsv', sep='\t', index=False)
print(ctrl.drop(columns='uncalled_genomes_and_missing_steps').to_string(index=False))
# step presence per control genus (fraction of genomes with each step)
sp = ST.merge(C[['genus_base']], left_on='genome_id', right_index=True)
sp = sp[sp.genus_base.isin([e[0] for e in EXPECT] + ['Prevotella', 'Schwartzia', 'Dialister'])]
spt = sp.groupby(['genus_base', 'product', 'route', 'step']).present.agg(['sum', 'size']).reset_index()
spt['frac'] = (spt['sum'] / spt['size']).round(2)
spt.to_csv(f'{a.out_tables}/C3_genus_step_presence.tsv', sep='\t', index=False)
# genus summary of all calls
gs = C.groupby('genus').agg(n=('origin', 'size'), acetate=('acetate', 'sum'), propionate=('propionate', 'sum'),
                            butyrate=('butyrate', 'sum')).sort_values('n', ascending=False)
gs.to_csv(f'{a.out_tables}/C3_calls_per_genus.tsv', sep='\t')

KO_TXT = {p: f"{int(C[p + '_kofam_only'].sum())} / {int(C.loc[C.origin == 'CEMG', p + '_kofam_only'].sum())} / "
              f"{int(C.loc[C.origin == 'RF', p + '_kofam_only'].sum())}" for p in ('acetate', 'propionate', 'butyrate')}
# 2. Table S5 -------------------------------------------------------------------------------------------------
with open(a.tableS6) as fh: cap = fh.readline().rstrip('\n')
T = pd.read_csv(a.tableS6, skiprows=1, dtype=str, keep_default_na=False)
assert len(T) == 412 and set(T.genome_id) == set(C.index)
assert {'Acetate', 'Propionate', 'Butyrate', 'Partial WLP'} <= set(T.columns)
T6 = T.copy()
for col, p in (('Acetate', 'acetate'), ('Propionate', 'propionate'), ('Butyrate', 'butyrate')):
    T6[col] = T6.genome_id.map(C[p].astype(int)).astype(str)
T6.insert(T6.columns.get_loc('Butyrate') + 1, 'VFA routes', T6.genome_id.map(C['vfa_routes']))
newcap = cap.split(',')[0].replace(
    'VFA pathways: complete (>=80%) in both gapseq and DRAM.',
    'VFA pathways: route-based call; a product is called when every required enzymatic step of at least one fermentation route is '
    'present, each step filled by a DRAM KOfam KO or a Bakta product name (acetate: Pta-AckA; propionate: succinate/methylmalonyl-CoA, '
    'acrylate or 1,2-propanediol; butyrate: Thl-Hbd-Crt-Bcd/EtfAB plus Ptb-Buk or butyryl-CoA:acetate CoA-transferase, the latter '
    "by DIAMOND); 'VFA routes' lists the complete routes. KOfam-only lower bound (all 412 / CEMG / RF): acetate " + KO_TXT['acetate']
    + ', propionate ' + KO_TXT['propionate'] + ', butyrate ' + KO_TXT['butyrate'] + '.')
assert newcap != cap.split(',')[0], 'caption text to replace not found'
chk = T.drop(columns=['Acetate', 'Propionate', 'Butyrate']).equals(T6.drop(columns=['Acetate', 'Propionate', 'Butyrate', 'VFA routes']))
assert chk, 'non-VFA columns of Table S6 changed'
with open(f'{a.out_tables}/Table_S6_v15.csv', 'w') as fh:
    fh.write('"' + newcap.replace('"', '""') + '"' + ',' * (T6.shape[1] - 1) + '\n')
    T6.to_csv(fh, index=False)
print('Table S6 v15 written; non-VFA columns identical to v14:', chk)

# 3. Fig S6 ---------------------------------------------------------------------------------------------------
H = pd.read_csv(a.hyddb, sep='\t').set_index('genome_id')
hyd = (H[['FeFe', 'NiFe_grp1_uptake', 'NiFe_grp2', 'NiFe_grp3', 'NiFe_grp4_Ech']].sum(axis=1) >= 1).reindex(C.index)
assert hyd.notna().all()
Ti = T.set_index('genome_id').reindex(C.index)
num = lambda c: Ti[c].astype(int).astype(bool)
F = pd.DataFrame({'Fibrolytic': num('Cellulose') | num('Hemicellulose') | num('Pectin'), 'Acetate': C.acetate,
                  'Partial WLP': num('Partial WLP'), 'Propionate': C.propionate, 'Butyrate': C.butyrate,
                  'Hydrogenase': hyd.astype(bool), 'Cellulose': num('Cellulose'), 'Hemicellulose': num('Hemicellulose'),
                  'Pectin': num('Pectin'), 'Starch': num('Starch'), 'origin': C.origin})
V15_PUBLISHED_NONVFA = {'Fibrolytic': (100, 27), 'Partial WLP': (237, 9), 'Hydrogenase': (192, 13), 'Cellulose': (52, 10),
                        'Hemicellulose': (90, 23), 'Pectin': (49, 23), 'Starch': (261, 40)}
for k, (c_, r_) in V15_PUBLISHED_NONVFA.items():
    got = (int(F.loc[F.origin == 'CEMG', k].sum()), int(F.loc[F.origin == 'RF', k].sum()))
    assert got == (c_, r_), (k, got, (c_, r_))
nC, nR = int((F.origin == 'CEMG').sum()), int((F.origin == 'RF').sum())
CEM, RFc = '#66c2a5', '#fc8d62'
plt.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Sans'})
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8), gridspec_kw={'width_ratios': [6, 6, 4.4]})
g1 = ['Fibrolytic', 'Acetate', 'Partial WLP', 'Propionate', 'Butyrate', 'Hydrogenase']
g2 = ['Cellulose', 'Hemicellulose', 'Pectin', 'Starch']
src = []
for ax, cats, pct, lab, ylab in ((axs[0], g1, False, 'A)', 'Number of representatives'),
                                 (axs[1], g1, True, 'B)', 'Percentage of representatives'),
                                 (axs[2], g2, False, 'C)', 'Number of representatives')):
    x = np.arange(len(cats)); w = 0.4
    vc = [int(F.loc[F.origin == 'CEMG', c].sum()) for c in cats]; vr = [int(F.loc[F.origin == 'RF', c].sum()) for c in cats]
    if pct: vc = [100 * v / nC for v in vc]; vr = [100 * v / nR for v in vr]
    ax.bar(x - w / 2, vc, w, color=CEM, label=f'CEMG (n = {nC})', edgecolor='white')
    ax.bar(x + w / 2, vr, w, color=RFc, label=f'RF (n = {nR})', edgecolor='white')
    for i in x:
        ax.text(i - w / 2, vc[i], f'{vc[i]:.0f}', ha='center', va='bottom', fontsize=7)
        ax.text(i + w / 2, vr[i], f'{vr[i]:.0f}', ha='center', va='bottom', fontsize=7)
    ax.set_xticks(x); ax.set_xticklabels(cats, rotation=35, ha='right'); ax.set_ylabel(ylab, fontweight='bold')
    ax.legend(frameon=False, loc='upper left' if lab == 'C)' else 'upper right'); ax.text(-0.12, 1.04, lab, transform=ax.transAxes, fontsize=18)
    for sp_ in ('top', 'right'): ax.spines[sp_].set_visible(False)
    for c, a1, a2 in zip(cats, vc, vr): src.append({'panel': lab[0], 'category': c, 'CEMG': round(a1, 2), 'RF': round(a2, 2)})
fig.tight_layout()
for ext in ('png', 'pdf', 'tiff'): fig.savefig(f'{a.out_figs}/{a.fig_name}.{ext}', dpi=300)
plt.close(fig)
pd.DataFrame(src).to_csv(f'{a.out_tables}/FigS7_v15_source.tsv', sep='\t', index=False)
print(pd.DataFrame(src).to_string(index=False))

# 4. Fig 6E basis ---------------------------------------------------------------------------------------------
GR = pd.read_csv(a.fba_grade, sep='\t').set_index('genome_id')
q = GR.index[(GR.grade == 'quantitative') & (GR.origin == 'CEMG')]
assert len(q) == 134 and set(q) == set(C.index[C.HQ134]), 'FBA quantitative set != HQ134'
D = pd.read_csv(a.fba_dep, sep='\t')
rows = []
for prod in ('acetate', 'propionate', 'butyrate'):
    d = D[D['product'] == prod].set_index('genome_id').grade.reindex(q)
    fba = d.isin(['evidence_strong', 'evidence_partial'])
    assessable = d.notna()
    mk = C.loc[q, prod]; mko = C.loc[q, f'{prod}_kofam_only']
    rows.append({'product': prod, 'n': 134, 'marker_route_complete': int(mk.sum()), 'marker_pct': round(100 * mk.mean(), 1),
                 'marker_kofam_only': int(mko.sum()), 'marker_kofam_only_pct': round(100 * mko.mean(), 1),
                 'fba_defensible': int(fba.sum()), 'fba_pct': round(100 * fba.mean(), 1), 'fba_assessable': int(assessable.sum()),
                 'both': int((mk & fba).sum()), 'marker_only': int((mk & ~fba).sum()), 'fba_only': int((~mk & fba).sum()),
                 'neither': int((~mk & ~fba).sum()),
                 'ratio_fba_over_marker': round(fba.sum() / mk.sum(), 2) if mk.sum() else np.nan})
e6 = pd.DataFrame(rows); e6.to_csv(f'{a.out_tables}/C4_Fig6E_marker_vs_fba_HQ134.tsv', sep='\t', index=False)
print(e6.to_string(index=False))

# 5. old vs new -----------------------------------------------------------------------------------------------
O = pd.read_csv(a.old, sep='\t', index_col='genome_id')
cmp_ = []
for p in ('acetate', 'propionate', 'butyrate'):
    o = O[f'{p}_complete'].astype(bool).reindex(C.index); n = C[p]; ko = C[f'{p}_kofam_only']
    for s, idx in (('all412', C.index), ('CEMG366', C.index[C.origin == 'CEMG']), ('RF46', C.index[C.origin == 'RF']),
                   ('HQ134', C.index[C.HQ134])):
        cmp_.append({'product': p, 'subset': s, 'keyword_rule': int(o[idx].sum()), 'route_rule': int(n[idx].sum()),
                     'route_rule_kofam_only': int(ko[idx].sum()),
                     'both': int((o[idx] & n[idx]).sum()), 'keyword_only': int((o[idx] & ~n[idx]).sum()),
                     'route_only': int((~o[idx] & n[idx]).sum())})
cmp_ = pd.DataFrame(cmp_); cmp_.to_csv(f'{a.out_tables}/C5_keyword_vs_route.tsv', sep='\t', index=False)
print(cmp_.to_string(index=False))
