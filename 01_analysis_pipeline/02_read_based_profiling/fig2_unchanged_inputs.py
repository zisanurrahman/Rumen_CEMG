#!/usr/bin/env python3
# Inputs for Fig 2 panels C-F, generated from the existing profiling tables (no re-profiling).
# C/D: trackB B2_mpa_species_occurrence_2x2_per_cow.tsv (asserted equal to a recount from mpa_species_relab.tsv).
# E: % of CEMG-only / RF-only MetaPhlAn4 species (>= 0.01%) whose name contains "SGB" (species-level genome bin without a
#    named reference); CEMG-only mean 22.9%.
# F: mean Kraken2 classification rate per arm from public_kraken/classification_rates.tsv (50% vs 58%).
import csv, os, statistics as st
RC = os.path.expandvars(os.path.expandvars('${ANALYSIS_DIR}')); RB = f'{RC}/ReadBased'
OUT = f'{RC}/Revision_2026-10-21/tables'
M = list(csv.reader(open(f'{RB}/matrices/mpa_species_relab.tsv'), delimiter='\t'))
h = M[0]; rows = M[1:]; feat = [r[0] for r in rows]; cols = {s: i for i, s in enumerate(h) if i > 0}
COWS = [f'C{i}' for i in range(1, 10)]
B2 = {(float(r['threshold']), r['cow']): r for r in csv.DictReader(open(f'{RB}/trackB/B2_mpa_species_occurrence_2x2_per_cow.tsv'), delimiter='\t')}
E = []
for thr in (0.01, 0.1):
    for c in COWS:
        cs = [s for s in cols if s.startswith(c + '_') and not s.endswith('_RF')]
        C = {feat[k] for k, r in enumerate(rows) if any(float(r[cols[s]]) >= thr for s in cs)}
        R = {feat[k] for k, r in enumerate(rows) if float(r[cols[c + '_RF']]) >= thr}
        b = B2[(thr, c)]
        assert (len(C - R), len(R - C), len(C & R)) == (int(b['CEMG_only']), int(b['RF_only']), int(b['shared'])), (thr, c)
        if thr == 0.01:
            E.append((c, 100 * sum('SGB' in f for f in C - R) / len(C - R), 100 * sum('SGB' in f for f in R - C) / len(R - C)))
with open(f'{OUT}/Fig2CD_mpa_species_2x2.tsv', 'w') as o:
    o.write('threshold\tcow\tCEMG_only\tshared\tRF_only\n')
    for thr in (0.01, 0.1):
        for c in COWS: b = B2[(thr, c)]; o.write(f"{thr}\t{c}\t{b['CEMG_only']}\t{b['shared']}\t{b['RF_only']}\n")
with open(f'{OUT}/Fig2E_uncharacterized_pct.tsv', 'w') as o:
    o.write('cow\tCEMG_only_pct\tRF_only_pct\n')
    for c, a, b in E: o.write(f'{c}\t{a:.2f}\t{b:.2f}\n')
r = [l.rstrip('\n').split('\t') for l in open(f'{RB}/public_kraken/classification_rates.tsv')]
assert len(r) == 107
cm = st.mean(float(x[2]) for x in r if x[1] == 'CEMG'); rm = st.mean(float(x[2]) for x in r if x[1] == 'RF')
assert round(cm) == 50 and round(rm) == 58
open(f'{OUT}/Fig2F_classification.tsv', 'w').write(f'type\tmean_pct_classified\nCEMG\t{cm:.3f}\nRF\t{rm:.3f}\n')
print('Fig 2C-F inputs written; E CEMG-only mean %.1f, RF-only mean %.1f' % (st.mean(e[1] for e in E), st.mean(e[2] for e in E)))
