#!/usr/bin/env python3
"""Final per-genome VFA table.
Primary call = route rule with each KO member filled by DRAM KOfam OR an accepted Bakta product name (vfa_routes.py --sens union).
Lower bound  = same rule, KOfam only (vfa_routes.py, no --sens).
Usage: vfa_final.py --union <vfa_calls_v15_routes_sens-union.tsv> --kofam <vfa_calls_v15_routes.tsv> --out <vfa_calls_v15_final.tsv>
Asserts: same 412 genomes and metadata; every KOfam-only route call is also a union call (the union can only add evidence)."""
import argparse, hashlib, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--union', required=True); ap.add_argument('--kofam', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--tabdir', default=None, help='folder with the rule table and name audit (default: folder of --out); rule-table outputs go here too')
a = ap.parse_args()
TD = a.tabdir or os.path.dirname(a.out)
U = pd.read_csv(a.union, sep='\t', index_col='genome_id', keep_default_na=False)
K = pd.read_csv(a.kofam, sep='\t', index_col='genome_id', keep_default_na=False)
assert len(U) == len(K) == 412 and set(U.index) == set(K.index)
K = K.loc[U.index]
for c in ('origin', 'genus', 'HQ134', 'gtdb_taxonomy'):
    assert (U[c].astype(str) == K[c].astype(str)).all(), c
ROUTES = [('acetate', 'pta_ackA'), ('propionate', 'succinate'), ('propionate', 'acrylate'), ('propionate', 'propanediol'),
          ('butyrate', 'ptb_buk'), ('butyrate', 'but')]
PRODUCTS = ['acetate', 'propionate', 'butyrate']
tf = lambda s: s.astype(str).map({'True': True, 'False': False})
for p, r in ROUTES:
    u, k = tf(U[f'{p}__{r}__complete']), tf(K[f'{p}__{r}__complete'])
    assert u.notna().all() and k.notna().all()
    assert not (k & ~u).any(), f'{p} {r}: KOfam-only call missing from union'
F = U[['origin', 'genus', 'gtdb_taxonomy', 'HQ134']].copy()
for p in PRODUCTS:
    F[p] = tf(U[p]); F[f'{p}_routes'] = U[f'{p}_routes']
    F[f'{p}_kofam_only'] = tf(K[p]); F[f'{p}_routes_kofam_only'] = K[f'{p}_routes']
    F[f'{p}_basis'] = ['kofam' if k else ('kofam+bakta_name' if u else '') for u, k in zip(F[p], F[f'{p}_kofam_only'])]
F['vfa_routes'] = U['vfa_routes']; F['n_but_hits'] = U['n_but_hits']; F['but_best_ref'] = U['but_best_ref']
for p, r in ROUTES:
    F[f'{p}__{r}__complete'] = tf(U[f'{p}__{r}__complete'])
    F[f'{p}__{r}__complete_kofam_only'] = tf(K[f'{p}__{r}__complete'])
    F[f'{p}__{r}__missing_steps'] = U[f'{p}__{r}__missing_steps']
    F[f'{p}__{r}__gapseq'] = U[f'{p}__{r}__gapseq']
F.to_csv(a.out, sep='\t')
md5 = hashlib.md5(open(a.out, 'rb').read()).hexdigest()
for p in PRODUCTS:
    print(p, 'primary', int(F[p].sum()), 'kofam_only', int(F[f'{p}_kofam_only'].sum()),
          '| CEMG', int(F.loc[F.origin == 'CEMG', p].sum()), 'RF', int(F.loc[F.origin == 'RF', p].sum()),
          'HQ134', int(F.loc[F.HQ134.astype(str) == 'True', p].sum()))
print('md5', md5)

# rule table with Bakta patterns and matched names
import sys as _s
_s.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vfa_routes as V
V.NAME = {k: v for k, v in V.NAME.items() if any(k in alt.split('+') for alt in pd.read_csv(os.path.join(TD, 'vfa_routes_rule_table.tsv'), sep='\t').alternative)}
rt = pd.read_csv(os.path.join(TD, 'vfa_routes_rule_table.tsv'), sep='\t')
au = pd.read_csv(os.path.join(TD, 'vfa_union_name_audit_sens-union.tsv'), sep='\t')
acc = au[au.decision.str.startswith('accepted')]
rt['bakta_name_patterns'] = rt.alternative.map(lambda s: ' + '.join(f'{k}: /{V.NAME[k]}/' if k in V.NAME else f'{k}: (KOfam only)' for k in s.split('+')))
rt['bakta_names_accepted_n_genomes'] = rt.alternative.map(lambda s: ' | '.join(
    f'{k}: ' + ('; '.join(f'{r.bakta_product} ({r.n_genomes})' + (' [FLAG joint Sdh/Frd]' if 'flagged' in r.decision else '')
                          for r in acc[acc.ko == k].itertuples()) or 'none') for k in s.split('+') if k in V.NAME))
rt['global_name_exclusion'] = V.NAME_EXCL
rt.to_csv(os.path.join(TD, 'vfa_routes_rule_table_final.tsv'), sep='\t', index=False)
ex = au[~au.decision.str.startswith('accepted')].groupby(['bakta_product', 'decision']).agg(
    steps=('steps', lambda x: ';'.join(sorted(set(';'.join(x).split(';'))))), n_genomes=('n_genomes', 'max')).reset_index()
ex.sort_values('n_genomes', ascending=False).to_csv(os.path.join(TD, 'vfa_union_names_not_accepted.tsv'), sep='\t', index=False)
print('rule table rows', len(rt), '| accepted name rows', len(acc), '| not-accepted names', len(ex))
print(ex.decision.str.split(':').str[0].value_counts().to_dict())
