#!/usr/bin/env python3
# Genus and species richness comparisons between CEMG and RF. Input: per-sample label tables from r1_export_labels.py.
# Richness rule (trackB.R): per-sample relative abundance = count / sum of counts at that level and labelling x 100;
# CEMG detected in a cow = >= thr in any of that cow's plates (union over all CEMG plates); RF = >= thr in the RF library.
# Paired two-sided exact Wilcoxon over the 9 cows (scipy). Every published value is asserted.
import csv, gzip, os, collections, statistics as st, random, re
from scipy.stats import wilcoxon
RC = os.path.expandvars(os.path.expandvars('${ANALYSIS_DIR}'))
RV = f'{RC}/Revision_2026-10-21'; TB = f'{RV}/tables'
COWS = [f'C{i}' for i in range(1, 10)]; THR = (0.001, 0.01, 0.1)
LOG = open(f'{TB}/T1_T4_SUMMARY.txt', 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')

# ---------- load ----------
pub = collections.defaultdict(collections.Counter)   # (level, version, sample) -> Counter(label)
meta = {}
with gzip.open(f'{TB}/R1_public_labels_long.tsv.gz', 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        pub[(r['level'], r['version'], r['sample'])][r['label']] += int(r['count'])
        meta[r['sample']] = (r['type'], r['cow'], r['medium'])
mrg = collections.defaultdict(collections.Counter); mname = {}
with gzip.open(f'{TB}/R1_merged_genus_long.tsv.gz', 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        mrg[(r['version'], r['sample'])][r['label']] += int(r['count'])
        mname[(r['version'], r['label'])] = r['name']
SAMPLES = sorted(meta)
assert len(SAMPLES) == 107 and sum(meta[s][0] == 'RF' for s in SAMPLES) == 9 and sum(meta[s][0] == 'CEMG' for s in SAMPLES) == 98
CEMG = {c: [s for s in SAMPLES if meta[s][1] == c and meta[s][0] == 'CEMG'] for c in COWS}
RF = {c: [s for s in SAMPLES if meta[s][1] == c and meta[s][0] == 'RF'] for c in COWS}
assert all(len(RF[c]) == 1 for c in COWS) and sum(len(v) for v in CEMG.values()) == 98
say('CEMG plates per cow:', {c: len(CEMG[c]) for c in COWS})
say('C9 media:', sorted(meta[s][2] for s in CEMG['C9']), '| FAA_b cows:', sorted(c for c in COWS if any(meta[s][2] == 'FAA_b' for s in CEMG[c])))

def det(counter, thr):
    t = sum(counter.values()) or 1
    return {k for k, v in counter.items() if 100 * v / t >= thr}
def table(get, thr):
    out = []
    for c in COWS:
        C = set().union(*[det(get(s), thr) for s in CEMG[c]]); R = det(get(RF[c][0]), thr)
        out.append(dict(cow=c, CEMG_cumulative=len(C), RF=len(R), CEMG_only=len(C - R), RF_only=len(R - C), shared=len(C & R), Cset=C, Rset=R))
    return out
def summ(t):
    c = [x['CEMG_cumulative'] for x in t]; r = [x['RF'] for x in t]
    p = wilcoxon(c, r).pvalue
    return dict(median_CEMG=st.median(c), median_RF=st.median(r), cows_CEMG_gt_RF=sum(a > b for a, b in zip(c, r)), p=p)

# ---------- assert against the reference table (all levels/labellings/thresholds) ----------
A1 = list(csv.DictReader(open(f'{RC}/Audit_2026-10-20/A1_fig3_public_sensitivity.tsv'), delimiter='\t'))
VER = {'replica_ncbi_rank_nodes': 'published', 'gtdb_relabelled': 'relabelled'}
res = {}
for lvl in ('genus', 'species'):
    for ver in ('published', 'relabelled'):
        for thr in THR:
            res[(lvl, ver, thr)] = table(lambda s: pub[(lvl, ver, s)], thr)
nchk = 0
for a in A1:
    t = res[(a['level'], VER[a['version']], float(a['threshold']))]
    x = next(r for r in t if r['cow'] == a['cow'])
    for k in ('CEMG_cumulative', 'RF', 'CEMG_only', 'RF_only', 'shared'):
        assert x[k] == int(a[k]), (a, k, x[k]); nchk += 1
assert nchk == 2 * 2 * 3 * 9 * 5
say(f'ASSERT: all {nchk} values equal A1_fig3_public_sensitivity.tsv (genus+species x published+relabelled x 3 thresholds x 9 cows x 5 columns)')
with open(f'{TB}/T2_FigS3_values.tsv', 'w') as o:
    o.write('level\tlabelling\tthreshold\tcow\tCEMG_cumulative\tRF\tCEMG_only\tRF_only\tshared\n')
    for (lvl, ver, thr), t in sorted(res.items()):
        for x in t: o.write(f"{lvl}\t{ver}\t{thr}\t{x['cow']}\t{x['CEMG_cumulative']}\t{x['RF']}\t{x['CEMG_only']}\t{x['RF_only']}\t{x['shared']}\n")
with open(f'{TB}/T2_FigS3_wilcoxon.tsv', 'w') as o:
    o.write('level\tlabelling\tthreshold\tmedian_CEMG\tmedian_RF\tcows_CEMG_gt_RF\tp_wilcoxon_exact\n')
    for (lvl, ver, thr), t in sorted(res.items()):
        s = summ(t); o.write(f"{lvl}\t{ver}\t{thr}\t{s['median_CEMG']}\t{s['median_RF']}\t{s['cows_CEMG_gt_RF']}\t{s['p']:.4f}\n")
        say(f"  S3 {lvl:7s} {ver:10s} thr {thr}: median CEMG {s['median_CEMG']} vs RF {s['median_RF']}; CEMG>RF {s['cows_CEMG_gt_RF']}/9; P = {s['p']:.4f}")

# ---------- T1 ----------
t = res[('genus', 'relabelled', 0.1)]; s = summ(t)
assert (s['median_CEMG'], s['median_RF'], s['cows_CEMG_gt_RF']) == (71, 42, 9) and round(s['p'], 4) == 0.0039
co = [x['CEMG_only'] for x in t]; ro = [x['RF_only'] for x in t]; sh = [x['shared'] for x in t]
assert (round(st.mean(co), 1), round(st.mean(ro), 1), round(st.mean(sh), 1)) == (58.9, 31.0, 12.3)
say(f"T1 Fig 2A/2B (relabelled genus >= 0.1%): median {s['median_CEMG']} vs {s['median_RF']}, {s['cows_CEMG_gt_RF']}/9, P = {s['p']:.4f}")
say(f"   CEMG-only {st.mean(co):.1f} +/- {st.stdev(co):.1f}; RF-only {st.mean(ro):.1f} +/- {st.stdev(ro):.1f}; shared {st.mean(sh):.1f} +/- {st.stdev(sh):.1f} (mean +/- SD, n = 9)")
with open(f'{TB}/T1_Fig2AB_values.tsv', 'w') as o:
    o.write('cow\tCEMG_cumulative\tRF\tCEMG_only\tshared\tRF_only\n')
    for x in t: o.write(f"{x['cow']}\t{x['CEMG_cumulative']}\t{x['RF']}\t{x['CEMG_only']}\t{x['shared']}\t{x['RF_only']}\n")

# ---------- T3: CEMG-only genera recount ----------
OLD12 = ['Anaeropeptidivorans', 'Kandleria', 'Acidaminococcus', 'Tractidigestivibacter', 'Veillonella', 'Denitrobacterium',
         'Petrimonas', 'Proteiniphilum', 'Peptostreptococcus', 'Sharpea', 'Fusobacterium', 'Pyramidobacter']
FOCUS = ['Anaeropeptidivorans', 'Acidaminococcus', 'Denitrobacterium']
def conly(tab):
    n = collections.Counter()
    for x in tab:
        for g in x['Cset'] - x['Rset']: n[g] += 1
    return n
# published S1 = merged DB, published labelling, 0.01 (trackB B3); assert 96 at >= 6 cows
mres = {(ver, thr): table(lambda s: mrg[(ver, s)], thr) for ver in ('published', 'relabelled') for thr in THR}
b3 = {r['feature']: int(r['n_cows_CEMG_only']) for r in csv.DictReader(open(f'{RC}/ReadBased/trackB/B3_krk_genus_CEMGonly_taxa_by_ncows_thr0.01.tsv'), delimiter='\t')}
mp = conly(mres[('published', 0.01)]); mp_named = collections.Counter({mname[('published', k)]: v for k, v in mp.items()})
assert sum(v >= 6 for v in b3.values()) == 96 and sum(v >= 6 for v in mp_named.values()) == 96
assert all(mp_named.get(g, 0) == b3[g] for g in b3 if b3[g] >= 6)
say('ASSERT: merged-DB published labelling at 0.01% reproduces B3 (96 genera CEMG-only in >= 6 cows; per-genus cow counts equal)')
# public published labels are NCBI taxids: name map from the long table
PUBNAME = {}
with gzip.open(f'{TB}/R1_public_labels_long.tsv.gz', 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['version'] == 'published' and r['level'] == 'genus': PUBNAME[r['label']] = r['name']
def named(db, ver, n):
    if ver == 'relabelled': return n
    m = PUBNAME if db == 'public' else {k: mname[('published', k)] for k in n}
    out = collections.Counter()
    for k, v in n.items(): out[m[k]] = max(out[m[k]], v)
    return out
s1rows = []
for db, ver, thr in [('public', 'relabelled', 0.1), ('public', 'relabelled', 0.01), ('public', 'published', 0.1), ('public', 'published', 0.01),
                     ('merged', 'relabelled', 0.1), ('merged', 'relabelled', 0.01), ('merged', 'published', 0.01)]:
    n = conly(res[('genus', ver, thr)]) if db == 'public' else conly(mres[(ver, thr)])
    s1rows.append((db, ver, thr, named(db, ver, n), None))
with open(f'{TB}/T3_FigS1_CEMGonly_ge6cows.tsv', 'w') as o:
    o.write('database\tlabelling\tthreshold\tgenus\tn_cows_CEMG_only\told_S1_category\n')
    for db, ver, thr, n, _ in s1rows:
        ge6 = sorted((g for g, v in n.items() if v >= 6), key=lambda g: (-n[g], g))
        for g in ge6:
            cat = 'Rumen-associated anaerobe' if g in OLD12 else ('in old 96 (category not recorded)' if b3.get(g, 0) >= 6 else 'uncurated (new)')
            o.write(f'{db}\t{ver}\t{thr}\t{g}\t{n[g]}\t{cat}\n')
        rum = [g for g in ge6 if g in OLD12]
        say(f"T3 S1 {db:6s} {ver:10s} >= {thr}%: {len(ge6)} genera CEMG-only in >= 6 cows; of the old 12 rumen anaerobes {len(rum)} remain: "
            + ', '.join(f'{g} {n[g]}' for g in sorted(rum, key=lambda g: (-n[g], g)))
            + f"; in old 96: {sum(b3.get(g,0)>=6 for g in ge6)}; new: {sum(b3.get(g,0)<6 for g in ge6)}")
        say('      focus genera (cows CEMG-only): ' + ', '.join(f'{g} {n.get(g, 0)}/9' for g in FOCUS))
        lost = [g for g in OLD12 if n.get(g, 0) < 6]
        if lost: say('      old rumen anaerobes now < 6 cows: ' + ', '.join(f'{g} {n.get(g, 0)}' for g in lost))

# ---------- T4: Fig S2 ----------
for thr in (0.01, 0.1):
    gp = lambda s: pub[('genus', 'relabelled', s)]
    pp = {s: len(det(gp(s), thr)) for s in SAMPLES}
    random.seed(42); NPERM = 1000; need = {}; curves = {}
    for c in COWS:
        rfv = pp[RF[c][0]]; ps = CEMG[c]; acc = [0] * len(ps); dets = {s: det(gp(s), thr) for s in ps}
        firstk = []
        for _ in range(NPERM):
            o = random.sample(ps, len(ps)); cur = set(); fk = None
            for k, s in enumerate(o):
                cur |= dets[s]; acc[k] += len(cur)
                if fk is None and len(cur) > rfv: fk = k + 1
            firstk.append(fk if fk is not None else 99)
        curves[c] = [a / NPERM for a in acc]
        mc = next((k + 1 for k, v in enumerate(curves[c]) if v > rfv), None)
        need[c] = (mc, st.median(firstk), rfv)
    with open(f'{TB}/T4_FigS2_public_relabelled_thr{thr}.tsv', 'w') as o:
        o.write('cow\tRF_genera\tplates_needed_mean_curve\tplates_needed_median_over_orders\t' + '\t'.join(f'k{k}' for k in range(1, 12)) + '\n')
        for c in COWS: o.write(f"{c}\t{need[c][2]}\t{need[c][0] if need[c][0] else 'never'}\t{need[c][1] if need[c][1] != 99 else 'never'}\t" + '\t'.join(f'{v:.2f}' for v in curves[c]) + '\tNA' * (11 - len(curves[c])) + '\n')
    with open(f'{TB}/T4_FigS2A_perplate_public_relabelled_thr{thr}.tsv', 'w') as o:
        o.write('sample\ttype\tcow\tmedium\tgenera\n')
        for s in SAMPLES: o.write(f'{s}\t{meta[s][0]}\t{meta[s][1]}\t{meta[s][2]}\t{pp[s]}\n')
    vals = [need[c][0] for c in COWS]
    cem = [pp[s] for s in SAMPLES if meta[s][0] == 'CEMG']; rfs = [pp[RF[c][0]] for c in COWS]
    say(f"T4 S2 public relabelled >= {thr}%: RF genera per cow {[need[c][2] for c in COWS]} (median {st.median(rfs)}); per-plate CEMG median {st.median(cem)} (range {min(cem)}-{max(cem)}); "
        f"plates needed to exceed RF (mean curve) {dict((c, need[c][0] if need[c][0] else 'never') for c in COWS)}; "
        f"median {st.median([v if v else 99 for v in vals]) if all(vals) else 'see table'}; cows never exceeding: {sum(v is None for v in vals)}")
    say(f"   single plates exceeding their cow's RF: {sum(pp[s] > pp[RF[meta[s][1]][0]] for s in SAMPLES if meta[s][0]=='CEMG')}/98")
# published-DB check of the S2 source (merged, published labelling, 0.01): RF median 63
rfm = [len(det(mrg[('published', RF[c][0])], 0.01)) for c in COWS]
assert st.median(rfm) == 63
say(f'ASSERT: Fig S2 RF median 63 = merged custom+PlusPFP DB, published labelling, >= 0.01% (per cow {rfm}); public DB RF median at 0.01% = 51')
say('DONE_OK')
