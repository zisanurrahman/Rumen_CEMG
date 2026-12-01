#!/usr/bin/env python3
"""Route-based acetate / propionate / butyrate calls for all 412 genomes.

Primary call (DRAM KOfam KO annotations):
  step present    = at least one alternative of the step is fully present (an alternative is a set of KOs that are all
                    required, e.g. methylmalonyl-CoA mutase = K01847, or K01848 + K01849)
  route complete  = every required step present
  product called  = at least one of its routes complete
The butyryl-CoA:acetate CoA-transferase (But) has no specific KEGG KO (K01034/K01035/K19709 are acetate/acetoacetate
CoA-transferases), so the But step is filled by a DIAMOND blastp hit of a Bakta protein to a reference But protein
(rule BUT_RULE below, fixed before the search results were seen).
Support: gapseq completeness of the matching MetaCyc route pathway(s) is reported beside each route (not used in the call).

Usage:
  vfa_routes.py --ko <dram_ko_long.tsv.gz> --kolist <kofam_ko_list.tsv> --but <but_hits.tsv.gz>
                --gapseq <gapseq_long.tsv.gz> --master <RumenCEMG_412reps_master.tsv> --gunc <GUNC_maxCSS_nucleotide.tsv>
                --out <dir> [--expect <frozen_expect.tsv>] [--perturb NAME] [--freeze]
Exit 1 if --expect is given and any count or per-genome call differs from the frozen values.
"""
import argparse, hashlib, os, re, sys, warnings
warnings.filterwarnings('ignore', 'This pattern has match groups')
import numpy as np, pandas as pd

# product, route, step, step label, alternatives (each a tuple of KOs required together), justification per alternative
R = []
def step(prod, route, st, label, alts):
    for kos, why in alts:
        R.append(dict(product=prod, route=route, step=st, step_label=label, alternative='+'.join(kos), why=why))

PTA = [(('K00625',), 'pta, phosphate acetyltransferase (EC 2.3.1.8), the canonical Pta'),
       (('K13788',), 'pta, the two-domain phosphate acetyltransferase (EC 2.3.1.8) of many Firmicutes'),
       (('K15024',), 'putative phosphotransacetylase (EC 2.3.1.8), KOfam alternative Pta family')]
ACK = [(('K00925',), 'ackA, acetate kinase (EC 2.7.2.1)'),
       (('K00932',), 'tdcD, propionate kinase of the acetate-kinase family; also phosphorylates acetate'),
       (('K19697',), 'pduW, propionate kinase of the acetate-kinase family; also phosphorylates acetate')]
step('acetate', 'pta_ackA', 'pta', 'phosphotransacetylase', PTA)
step('acetate', 'pta_ackA', 'ack', 'acetate kinase', ACK)

step('propionate', 'succinate', 'frd', 'fumarate reductase (catalytic flavoprotein)', [
    (('K00244',), 'frdA flavoprotein; KOfam names it succinate dehydrogenase, the same subunit reduces fumarate in anaerobes'),
    (('K00239',), 'sdhA flavoprotein; Bacteroidota fumarate reductases are assigned here because KOfam splits Sdh/Frd by lineage'),
    (('K18556',), 'NADH-dependent fumarate reductase subunit A (EC 1.3.1.6)')])
step('propionate', 'succinate', 'mcm', 'methylmalonyl-CoA mutase', [
    (('K01847',), 'mcm, single-chain methylmalonyl-CoA mutase (EC 5.4.99.2)'),
    (('K01848', 'K01849'), 'mcmA1 + mcmA2, the two-chain mutase (N- and C-terminal parts, both needed)')])
step('propionate', 'succinate', 'mce', 'methylmalonyl-CoA epimerase', [
    (('K05606',), 'mce, methylmalonyl-CoA epimerase (EC 5.1.99.1), converts (R)- to (S)-methylmalonyl-CoA')])
step('propionate', 'succinate', 'mmd', 'methylmalonyl-CoA decarboxylase or transcarboxylase', [
    (('K01604',), 'mmdA, Na+-pumping methylmalonyl-CoA decarboxylase alpha (EC 7.2.4.3), Veillonella/Selenomonas type'),
    (('K11264',), 'soluble methylmalonyl-CoA decarboxylase (EC 4.1.1.-)'),
    (('K18426',), 'ethylmalonyl-CoA/methylmalonyl-CoA decarboxylase'),
    (('K17489',), 'methylmalonyl-CoA carboxyltransferase 12S subunit (EC 2.1.3.1), Propionibacterium transcarboxylase'),
    (('K20509', 'K23351'), 'MMD complex: carboxybiotin decarboxylase beta (EC 7.2.4.1) + biotin carrier gamma; KOfam often misses alpha'),
    (('K23351', 'K23352'), 'MMD complex: gamma + delta subunits, named glutaconyl-CoA/methylmalonyl-CoA decarboxylase by KEGG')])
step('propionate', 'succinate', 'release', 'propionyl-CoA release (CoA-transferase, or Pta + kinase)', [
    (('K18118',), 'succinyl-CoA:acetate/propionate CoA-transferase family (EC 2.8.3.18), ScpC-type CoA transfer to succinate'),
    (('K01067',), 'acetyl-CoA hydrolase/transferase family (EC 3.1.2.1); contains propionyl-CoA:succinate CoA-transferase ScpC'),
    (('K01026',), 'pct, propionate CoA-transferase (EC 2.8.3.1)'),
    *[((p[0][0], a[0][0]), f'equivalent release: {p[1].split(",")[0]} then {a[1].split(",")[0]} (propionyl-P route)')
      for p in PTA for a in ACK]])

step('propionate', 'acrylate', 'lcd', 'lactoyl-CoA dehydratase', [
    (('K20626', 'K20627'), 'lcdA + lcdB, lactoyl-CoA dehydratase alpha and beta (EC 4.2.1.54), both needed')])
step('propionate', 'acrylate', 'acr', 'acryloyl-CoA reductase', [
    (('K20143',), 'acrC, acrylyl-CoA reductase (NADH) (EC 1.3.1.95), Clostridium propionicum / Megasphaera type'),
    (('K19745',), 'acuI, acrylyl-CoA reductase (NADPH)'),
    (('K15020',), 'acryloyl-CoA reductase (EC 1.3.1.84)'),
    (('K14469',), 'trifunctional propionyl-CoA synthase including acrylyl-CoA reductase (EC 1.3.1.84)')])
step('propionate', 'acrylate', 'pct', 'propionate CoA-transferase', [
    (('K01026',), 'pct, propionate CoA-transferase (EC 2.8.3.1), releases propionate and activates lactate')])

step('propionate', 'propanediol', 'pdu_dh', 'diol dehydratase', [
    (('K01699', 'K13919', 'K13920'), 'pduCDE, B12-dependent propanediol dehydratase, all three subunits'),
    (('K06120', 'K06121', 'K06122'), 'dhaBCE, B12-dependent glycerol dehydratase, all three subunits; also dehydrates 1,2-propanediol')])
step('propionate', 'propanediol', 'pduP', 'propionaldehyde dehydrogenase (CoA-acylating)', [
    (('K13922',), 'pduP, propionaldehyde dehydrogenase (EC 1.2.1.87)')])
step('propionate', 'propanediol', 'pduL', 'phosphate propanoyltransferase', [
    (('K13923',), 'pduL, phosphate propanoyltransferase (EC 2.3.1.222)')])
step('propionate', 'propanediol', 'propK', 'propionate kinase', [
    (('K19697',), 'pduW, propionate kinase (EC 2.7.2.15)'),
    (('K00932',), 'tdcD, propionate kinase (EC 2.7.2.15)'),
    (('K00925',), 'ackA, acetate kinase; also phosphorylates propionyl-phosphate')])

for rt in ('ptb_buk', 'but'):
    step('butyrate', rt, 'thl', 'thiolase (acetyl-CoA C-acetyltransferase)', [
        (('K00626',), 'atoB/thl, acetyl-CoA C-acetyltransferase (EC 2.3.1.9)'),
        (('K00632',), 'fadA, acetyl-CoA acyltransferase (EC 2.3.1.16), also condenses two acetyl-CoA')])
    step('butyrate', rt, 'hbd', '3-hydroxybutyryl-CoA dehydrogenase', [
        (('K00074',), 'hbd, 3-hydroxybutyryl-CoA dehydrogenase (EC 1.1.1.157)'),
        (('K07516',), '3-hydroxyacyl-CoA dehydrogenase (EC 1.1.1.35), accepts the C4 substrate'),
        (('K01782',), 'fadB multifunctional 3-hydroxyacyl-CoA dehydrogenase / enoyl-CoA hydratase')])
    step('butyrate', rt, 'crt', 'crotonase (enoyl-CoA hydratase)', [
        (('K01715',), 'crt, short-chain-enoyl-CoA hydratase (EC 4.2.1.150)'),
        (('K01692',), 'enoyl-CoA hydratase (EC 4.2.1.17)'),
        (('K01782',), 'fadB multifunctional, includes enoyl-CoA hydratase')])
    step('butyrate', rt, 'bcd_etf', 'butyryl-CoA dehydrogenase with electron-transfer flavoprotein', [
        (('K00248', 'K03521', 'K03522'), 'bcd + etfB + etfA, the electron-bifurcating Bcd-EtfAB complex, all three needed')])
step('butyrate', 'ptb_buk', 'ptb', 'phosphate butyryltransferase', [
    (('K00634',), 'ptb, phosphate butyryltransferase (EC 2.3.1.19)')])
step('butyrate', 'ptb_buk', 'buk', 'butyrate kinase', [
    (('K00929',), 'buk, butyrate kinase (EC 2.7.2.7)')])
step('butyrate', 'but', 'but', 'butyryl-CoA:acetate CoA-transferase', [
    (('BUT_DIAMOND',), 'no specific KEGG KO; DIAMOND hit to a reference But protein (BUT_RULE)')])
RULE = pd.DataFrame(R)

# Fixed before the DIAMOND output was read.
BUT_RULE = dict(best_hit_must_be='But reference (not a competitor)', min_pident=50.0, min_qcov=0.8, min_scov=0.8, max_evalue=1e-10)
BUT_REFS = {'G2SYC0', 'B0MC58', 'C7H5K4', 'C4Z8H6', 'A0AAQ2U860', 'A0A2G3E9N4', 'A0A1M6ASY3', 'A0A2G3E5S5'}
BUT_COMPETITORS = {'P38942', 'P38946', 'P52043', 'P32316', 'B3EY95', 'Q9RM86'}

# Sensitivity only (--sens bakta_union): a step also counts as present if a Bakta 1.10.4 CDS product name matches.
BAKTA_STEP = {'pta': r'^phosphate acetyltransferase$|^phosphotransacetylase \(includes|^ethanolamine utilization phosphate acetyltransferase',
              'ack': r'^acetate kinase|^propionate kinase',
              'frd': r'fumarate reductase.*flavoprotein|succinate dehydrogenase.*flavoprotein',
              'mcm': r'methylmalonyl-coa mutase', 'mce': r'methylmalonyl-coa epimerase',
              'mmd': r'methylmalonyl-coa decarboxylase|methylmalonyl-coa carboxyltransferase|oxaloacetate/methylmalonyl-coa decarboxylase',
              'release': r'propionyl coa:succinate coa transferase|propionate coa-transferase',
              'lcd': r'lactoyl-coa dehydratase', 'acr': r'acryloyl-coa reductase$|acrylyl-coa reductase', 'pct': r'propionate coa-transferase',
              'pdu_dh': r'propanediol dehydratase, large|propanediol dehydratase large', 'pduP': r'propionaldehyde dehydrogenase',
              'pduL': r'phosphate propanoyltransferase', 'propK': r'^propionate kinase|^acetate kinase',
              'hbd': r'3-hydroxybutyryl-coa dehydrogenase', 'crt': r'crotonase|3-hydroxybutyryl-coa dehydratase|^enoyl-coa hydratase',
              'bcd_etf': r'^butyryl-coa dehydrogenase', 'ptb': r'phosphate butyryltransferase', 'buk': r'butyrate kinase',
              'but': r'butyryl-coa:acetate coa-transferase'}

# PRIMARY (--sens union): a KO member also counts as present when a Bakta 1.10.4 CDS product name (lower case,
# regex search) matches its pattern below. Names matching NAME_EXCL never count. KOs without a pattern are KOfam-only.
NAME = {
    'K00625': r'^phosphate acetyltransferase$|^ethanolamine utilization phosphate acetyltransferase',
    'K00925': r'^acetate kinase( \d)?$',
    'K00932': r'^propionate kinase$',
    'K00244': r'fumarate reductase.*flavoprotein|flavoprotein.*fumarate reductase',
    'K18556': r'nadh-dependent fumarate reductase',
    'K01847': r'^methylmalonyl-coa mutase$|^methylmalonyl-coa mutase,? large subunit$',
    'K01848': r'^methylmalonyl-coa mutase,? n-terminal',
    'K01849': r'^methylmalonyl-coa mutase,? c-terminal',
    'K05606': r'methylmalonyl-coa epimerase',
    'K01604': r'^methylmalonyl-coa decarboxylase,? (subunit )?alpha',
    'K11264': r'^methylmalonyl-coa decarboxylase$',
    'K20509': r'methylmalonyl-coa decarboxylase,? (subunit )?beta|oxaloacetate/methylmalonyl-coa decarboxylase,? beta',
    'K23351': r'methylmalonyl-coa decarboxylase,? (subunit )?gamma',
    'K23352': r'methylmalonyl-coa decarboxylase,? (subunit )?delta',
    'K18118': r'propionyl[- ]coa:succinate coa[- ]transferase|^succinyl-coa:acetate coa-transferase$',
    'K01026': r'^propionate coa-transferase|^propionate coenzyme a-transferase',
    'K20626': r'lactoyl-coa dehydratase,? (subunit )?alpha',
    'K20627': r'lactoyl-coa dehydratase,? (subunit )?beta',
    'K20143': r'^acryloyl-coa reductase$|^acryl(o)?yl-coa reductase \(nadh\)',
    'K19745': r'acrylyl-coa reductase acui',
    'K01699': r'propanediol dehydratase,? large', 'K13919': r'propanediol dehydratase,? medium',
    'K13920': r'propanediol dehydratase,? small',
    'K06120': r'^glycerol dehydratase,? large', 'K06121': r'^glycerol dehydratase,? medium', 'K06122': r'^glycerol dehydratase,? small',
    'K13922': r'propionaldehyde dehydrogenase',
    'K13923': r'^phosphate propanoyltransferase$',
    'K00626': r'^acetyl-coa acetyltransferase$|^acetyl-coa c-acetyltransferase$|^acetoacetyl-coa thiolase$',
    'K00632': r'^acetyl-coa c-acyltransferase$',
    'K00074': r'^3-hydroxybutyryl-coa dehydrogenase$',
    'K07516': r'^3-hydroxyacyl-coa dehydrogenase$',
    'K01715': r'^crotonase$|^3-hydroxybutyryl-coa dehydratase$|^short-chain-enoyl-coa hydratase$',
    'K01692': r'^enoyl-coa hydratase$',
    'K00248': r'^butyryl-coa dehydrogenase$',
    'K03521': r'^electron transfer flavoprotein,? (subunit )?beta(-subunit| subunit)?( etfb)?$',
    'K03522': r'^electron transfer flavoprotein,? (subunit )?alpha(-subunit| subunit)?( fixb| apoprotein)?$',
    'K00634': r'^phosphate butyryltransferase$',
    'K00929': r'^butyrate kinase( \d)?$',
    'BUT_DIAMOND': r'^butyryl-coa:acetate coa-transferase$',
}
NAME_EXCL = r'family protein|domain-containing|domain protein|putative|\(pseudo\)|hypothetical|-ubiquinone|quinone oxidoreductase'
# Excluded name classes. Each can be added back (--add_back CLASS) to measure its effect on the counts; never in the primary call.
ADDBACK = {
    'sdh_only_names':      (['K00244'], r'^succinate dehydrogenase( flavoprotein subunit)?$', 'succinate dehydrogenase, not fumarate reductase'),
    'frd_domain_protein':  (['K00244'], r'fumarate reductase/succinate dehydrogenase flavoprotein.*domain', 'domain-level name'),
    'frd_no_subunit':      (['K00244'], r'^fumarate reductase( \(quinol\))?$', 'subunit not named'),
    'pta_ptb_family':      (['K00625'], r'^phosphotransacetylase \(includes|^phosphate acetyltransferase/phosphate butyryltransferase', 'Pta/Ptb family name'),
    'mcm_small_subunit':   (['K01847'], r'methylmalonyl-coa mutase small subunit', 'non-catalytic small subunit'),
    'mmd_5s_epsilon':      (['K01604'], r'carboxyltransferase 5s|decarboxylase subunit epsilon', 'non-carboxyltransferase subunit'),
    'generic_coa_transferase': (['K18118'], r'^coa[- ]transferase$', 'non-specific CoA-transferase'),
    'acui_putative':       (['K19745'], r'putative acrylyl-coa reductase acui', 'putative'),
    'pdu_no_subunit':      (['K01699'], r'^propanediol dehydratase$', 'subunit not named'),
    'crt_family':          (['K01692'], r'enoyl-coa hydratase/isomerase family|crotonase/enoyl-coa hydratase family|enoyl-coa hydratase/carnithine racemase', 'family name'),
    'etf_alpha_and_beta':  (['K03521', 'K03522'], r'^electron transfer flavoprotein,? alpha and beta subunits$|alpha/beta', 'one name used for both subunits'),
    'etf_fixA_as_beta_only': (['K03521'], r'^electron transfer flavoprotein,? alpha and beta subunits$', 'same names, counted as EtfB only (Bakta gene fixA)'),
    'etf_fix_family':      (['K03521', 'K03522'], r'/fix[ab] family protein', 'family name'),
    'etf_carnitine':       (['K03522'], r'for carnitine metabolism', 'carnitine-pathway Etf'),
    'mmd_carboxyltransferase_names': (['K01604'], r'^methylmalonyl-coa carboxyl?transferase( 12s subunit)?$|carboxyltransferase subunit / methylmalonyl', 'homologue of acyl-CoA carboxylase CT (K01966), excluded on the KO side too'),
    'buk_putative':        (['K00929'], r'^putative butyrate kinase$', 'putative'),
}
R2_REMOVED = ['K20509+K23351', 'K23351+K23352']   # rule revision (default --rule_rev r2)
DROP_JOINT_FRD = r'succinate dehydrogenase'   # --drop_joint_frd: sensitivity, accept only names that say fumarate reductase alone

# broad net used only to list what was looked at and not accepted (kept for review)
STEP_NET = {'pta': r'acetyltransferase|phosphotransacetylase', 'ack': r'acetate kinase|propionate kinase',
            'frd': r'fumarate reductase|succinate dehydrogenase', 'mcm': r'methylmalonyl-coa mutase|isobutyryl-coa mutase',
            'mce': r'epimerase', 'mmd': r'methylmalonyl-coa decarboxylase|methylmalonyl-coa carboxyltransferase|oxaloacetate/methylmalonyl',
            'release': r'coa[- ]transferase|coa transferase', 'lcd': r'lactoyl-coa', 'acr': r'acryl',
            'pdu_dh': r'propanediol dehydratase|glycerol dehydratase|diol dehydratase', 'pduP': r'propionaldehyde',
            'pduL': r'propanoyltransferase', 'propK': r'propionate kinase', 'thl': r'acetyltransferase|thiolase|acyltransferase',
            'hbd': r'3-hydroxy', 'crt': r'crotonase|enoyl-coa hydratase|dehydratase', 'bcd_etf': r'butyryl-coa dehydrogenase|electron transfer flavoprotein',
            'ptb': r'butyryltransferase', 'buk': r'butyrate kinase', 'but': r'butyryl-coa:acetate'}

GAPSEQ_ROUTE = {('acetate', 'pta_ackA'): ['PWY0-1312'],
                ('propionate', 'succinate'): ['P108-PWY', 'PWY0-43'],
                ('propionate', 'acrylate'): ['PWY-5494'],
                ('propionate', 'propanediol'): ['PWY-7013'],
                ('butyrate', 'ptb_buk'): ['CENTFERM-PWY'],
                ('butyrate', 'but'): ['AC-BUT-COATRANS']}
ROUTES = list(GAPSEQ_ROUTE)
PRODUCTS = ['acetate', 'propionate', 'butyrate']


def but_calls(path, gids, rule=BUT_RULE):
    h = pd.read_csv(path, sep='\t', header=None,
                    names=['genome_id', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen', 'evalue', 'bitscore'])
    h['acc'] = h.sseqid.str.split('|').str[1]
    assert set(h.acc) <= BUT_REFS | BUT_COMPETITORS, set(h.acc) - BUT_REFS - BUT_COMPETITORS
    assert set(h.genome_id) <= set(gids)
    best = h.sort_values(['bitscore', 'pident'], ascending=False).drop_duplicates(['genome_id', 'qseqid'])
    best = best.assign(is_but_ref=best.acc.isin(BUT_REFS), qcov=best.length / best.qlen, scov=best.length / best.slen)
    best['pass'] = (best.is_but_ref & (best.pident >= rule['min_pident']) & (best.qcov >= rule['min_qcov'])
                    & (best.scov >= rule['min_scov']) & (best.evalue <= rule['max_evalue']))
    return best


def main():
    ap = argparse.ArgumentParser()
    for a in ('ko', 'kolist', 'but', 'gapseq', 'master', 'gunc', 'out'):
        ap.add_argument('--' + a, required=True)
    ap.add_argument('--expect'); ap.add_argument('--perturb', default=''); ap.add_argument('--freeze', action='store_true')
    ap.add_argument('--but_pident', type=float, default=None)
    ap.add_argument('--sens', default='', choices=['', 'no_mmd_complex', 'no_pta_release', 'strict_both', 'bakta_union', 'union'])
    ap.add_argument('--add_back', action='append', default=[], choices=list(ADDBACK))
    ap.add_argument('--drop_joint_frd', action='store_true')
    ap.add_argument('--bakta', help='bakta_names.tsv.gz (genome, gene, product, n); needed for --sens bakta_union')
    ap.add_argument('--rule_rev', default='r2', choices=['r2', 'c2'],
                    help='r2 (default, section C3): MMD complex alternatives without the alpha carboxyltransferase removed; c2: section C2 rule')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tag = (f'_perturb-{a.perturb}' if a.perturb else '') + (f'_butpid{int(a.but_pident)}' if a.but_pident else '') \
        + (f'_sens-{a.sens}' if a.sens else '') + (('_addback-ALL' if len(a.add_back) == len(ADDBACK) else ''.join(f'_addback-{x}' for x in a.add_back)) if a.add_back else '') + ('_dropjointfrd' if a.drop_joint_frd else '')

    M = pd.read_csv(a.master, sep='\t', dtype=str).set_index('genome_id')
    for c in ('origin', 'checkm2_completeness', 'checkm2_contamination', 'gtdb_taxonomy'):
        assert c in M.columns, c
    assert len(M) == 412 and M.index.is_unique
    gids = sorted(M.index)
    G = pd.read_csv(a.gunc, sep='\t', dtype=str).set_index('genome')
    assert 'pass.GUNC' in G.columns and set(G.index) == set(gids)

    kl = pd.read_csv(a.kolist, sep='\t', dtype=str, usecols=['knum', 'definition']).set_index('knum')
    rule = RULE.copy()
    if a.rule_rev == 'r2':                            # rule r2: these lack K01604, the alpha subunit acting on methylmalonyl-CoA
        n0 = len(rule); rule = rule[~rule.alternative.isin(R2_REMOVED)]
        assert len(rule) == n0 - len(R2_REMOVED), 'r2: alternatives to remove not found in RULE'
    if a.sens in ('no_mmd_complex', 'strict_both'):   # sensitivity: decarboxylation only by an alpha/soluble/transcarboxylase KO
        rule = rule[~rule.alternative.isin(['K20509+K23351', 'K23351+K23352'])]
    if a.sens in ('no_pta_release', 'strict_both'):   # sensitivity: release only by a CoA-transferase KO
        rule = rule[~((rule.step == 'release') & rule.alternative.str.contains(r'\+'))]
    rule = rule.reset_index(drop=True)
    if a.perturb == 'unknown_ko':                     # a KO that KOfam does not have must stop the run
        rule.loc[0, 'alternative'] = 'K99999'
    kos_in_rule = sorted({k for alt in rule.alternative for k in alt.split('+') if k != 'BUT_DIAMOND'})
    missing = [k for k in kos_in_rule if k not in kl.index]
    assert not missing, f'rule KOs absent from the KOfam list used by DRAM: {missing}'
    rule['kofam_definition'] = rule.alternative.map(lambda s: ' + '.join(kl.definition.get(k, 'DIAMOND vs reference But set')
                                                                     for k in s.split('+')))

    K = pd.read_csv(a.ko, sep='\t', header=None, names=['genome_id', 'ko', 'n'])
    ng = K[K.ko == '__n_genes__'].set_index('genome_id').n
    assert set(ng.index) == set(gids) and len(ng) == 412, 'DRAM KO table genome set != master 412'
    K = K[K.ko != '__n_genes__']
    assert K.ko.str.match(r'^K\d{5}$').all(), K[~K.ko.str.match(r'^K\d{5}$')].ko.unique()[:5]
    if a.perturb == 'drop_genome':                    # one genome missing from the KO table must stop the run
        K = K[K.genome_id != gids[0]]; ng = ng.drop(gids[0])
        assert set(ng.index) == set(gids), 'DRAM KO table genome set != master 412'
    if a.perturb == 'drop_ko_K01026':                 # remove pct everywhere: acrylate calls must vanish -> counts change
        K = K[K.ko != 'K01026']
    P = set(zip(K.genome_id, K.ko))

    pid = a.but_pident if a.but_pident is not None else BUT_RULE['min_pident']
    bb = but_calls(a.but, gids, dict(BUT_RULE, min_pident=pid))
    if a.perturb == 'but_any_hit':                    # accept competitor best hits: But calls must inflate -> counts change
        bb['pass'] = (bb.pident >= pid) & (bb.qcov >= 0.8) & (bb.scov >= 0.8)
    but_g = bb[bb['pass']].groupby('genome_id').agg(n_but=('qseqid', 'size'), but_best_ref=('acc', 'first'),
                                                    but_pident=('pident', 'max'))
    bb.to_csv(os.path.join(a.out, f'but_diamond_besthits{tag}.tsv'), sep='\t', index=False)
    for g, _ in but_g.iterrows():
        P.add((g, 'BUT_DIAMOND'))

    BKN = set()
    if a.sens == 'union':
        bk = pd.read_csv(a.bakta, sep='\t', header=None, names=['genome_id', 'gene', 'product', 'n'], keep_default_na=False)
        assert set(bk.genome_id) <= set(gids) and bk.genome_id.nunique() >= 400
        if a.perturb == 'drop_bakta_names':           # remove the Bakta evidence: union counts must fall back -> check fails
            bk = bk.iloc[0:0]
        pl = bk['product'].str.lower(); excl = pl.str.contains(NAME_EXCL, regex=True)
        kos_r = {k for alt in rule.alternative for k in alt.split('+')}
        names = {k: v for k, v in NAME.items() if k in kos_r}
        dropped = set(NAME) - set(names)
        assert dropped == (set() if a.rule_rev == 'c2' else {'K20509', 'K23351', 'K23352'}), dropped
        aud = []
        for k, rx in names.items():
            hit = pl.str.contains(rx, regex=True)
            if k == 'K00244' and a.drop_joint_frd:
                hit = hit & ~pl.str.contains(DROP_JOINT_FRD)
            for g in bk.genome_id[hit & ~excl].unique():
                BKN.add((g, k))
            for nm, d in bk[hit].groupby('product'):
                aud.append({'ko': k, 'steps': ';'.join(sorted(set(rule.step[rule.alternative.str.split('+').map(lambda x: k in x)]))),
                            'pattern': rx, 'bakta_product': nm, 'n_genomes': d.genome_id.nunique(),
                            'decision': 'excluded (NAME_EXCL)' if excl[d.index].all() else 'accepted'})
        accepted_names = {r['bakta_product'] for r in aud if r['decision'] == 'accepted'}
        for st, rx in STEP_NET.items():
            hit = pl.str.contains(rx, regex=True)
            for nm, d in bk[hit].groupby('product'):
                if nm in accepted_names: continue
                aud.append({'ko': '', 'steps': st, 'pattern': 'audit net: ' + rx, 'bakta_product': nm,
                            'n_genomes': d.genome_id.nunique(), 'decision': 'not accepted'})
        for cls in a.add_back:
            kk, rx, _ = ADDBACK[cls]
            for g in bk.genome_id[pl.str.contains(rx, regex=True)].unique():
                for k in kk: BKN.add((g, k))
        cls_of = {}
        for cls, (kk, rx, why) in ADDBACK.items():
            for nm in bk['product'][pl.str.contains(rx, regex=True)].unique(): cls_of.setdefault(nm, f'{cls} ({why})')
        for r in aud:
            if r['bakta_product'] in cls_of and r['decision'] != 'accepted': r['decision'] = 'excluded: ' + cls_of[r['bakta_product']]
            elif r['decision'] == 'accepted' and re.search(r'succinate dehydrogenase', r['bakta_product'], re.I):
                r['decision'] = 'accepted, flagged: joint Sdh/Frd family name (sensitivity --drop_joint_frd)'
        for r in aud:                                 # r2: names of the removed MMD-complex KOs are recorded with that reason
            if r['decision'] == 'not accepted' and any(re.search(NAME[k], r['bakta_product'].lower()) for k in dropped):
                r['decision'] = 'not accepted: KO only in the MMD-complex alternatives removed in C3 (no alpha K01604)'
        pd.DataFrame(aud).to_csv(os.path.join(a.out, f'vfa_union_name_audit{tag}.tsv'), sep='\t', index=False)

    def has(g, alt):
        return all((g, k) in P or (g, k) in BKN for k in alt.split('+'))

    def label(g, alt):
        return alt + ''.join(f'[name:{k}]' for k in alt.split('+') if (g, k) not in P)
    BK = set()
    if a.sens == 'bakta_union':
        bk = pd.read_csv(a.bakta, sep='\t', header=None, names=['genome_id', 'gene', 'product', 'n'], keep_default_na=False)
        assert set(bk.genome_id) <= set(gids)
        prod_l = bk['product'].str.lower()
        for st, rx in BAKTA_STEP.items():
            for g in bk.genome_id[prod_l.str.contains(rx, regex=True)].unique():
                BK.add((g, st))

    gl = pd.read_csv(a.gapseq, sep='\t', dtype={'Completeness': float})
    assert {'genome_id', 'ID', 'Completeness'} <= set(gl.columns) and gl.Completeness.max() <= 100.0
    assert set(gl.genome_id) == set(gids)
    need = sorted({i for v in GAPSEQ_ROUTE.values() for i in v})
    gl = gl[gl.ID.isin(need)]
    assert set(gl.ID) == set(need), set(need) - set(gl.ID)
    gw = gl.pivot_table(index='genome_id', columns='ID', values='Completeness', aggfunc='max').reindex(gids) / 100.0
    assert gw.notna().all().all()

    out = pd.DataFrame(index=pd.Index(gids, name='genome_id'))
    org = M.origin.reindex(gids)
    if a.perturb == 'swap_origin':                    # relabel the first CEMG propionate-called genome as RF -> counts change
        pass
    out['origin'] = org.values
    out['gtdb_taxonomy'] = M.gtdb_taxonomy.reindex(gids).values
    out['genus'] = out.gtdb_taxonomy.str.extract(r'g__([^;]*)')[0].replace('', 'unclassified').fillna('unclassified')
    comp = M.checkm2_completeness.astype(float).reindex(gids); cont = M.checkm2_contamination.astype(float).reindex(gids)
    out['HQ134'] = ((out.origin == 'CEMG') & (comp >= 90) & (cont <= 5) & (G['pass.GUNC'].reindex(gids) == 'True')).values
    assert int(out.HQ134.sum()) == 134, int(out.HQ134.sum())
    out['dram_n_genes'] = ng.reindex(gids).values

    step_rows = []
    for (prod, rt) in ROUTES:
        sub = rule[(rule['product'] == prod) & (rule.route == rt)]
        steps = list(dict.fromkeys(sub.step))
        pres = {}
        for st in steps:
            alts = sub[sub.step == st].alternative.tolist()
            pres[st] = [next((label(g, al) for al in alts if has(g, al)), 'bakta_name' if (g, st) in BK else '') for g in gids]
            for g, v in zip(gids, pres[st]):
                step_rows.append({'genome_id': g, 'product': prod, 'route': rt, 'step': st, 'filled_by': v, 'present': v != ''})
        comp_ = np.array([all(pres[st][i] != '' for st in steps) for i in range(len(gids))])
        out[f'{prod}__{rt}__complete'] = comp_
        out[f'{prod}__{rt}__missing_steps'] = [';'.join(st for st in steps if pres[st][i] == '') for i in range(len(gids))]
        out[f'{prod}__{rt}__gapseq'] = gw[GAPSEQ_ROUTE[(prod, rt)]].max(axis=1).round(4).values
    for prod in PRODUCTS:
        rts = [rt for (p, rt) in ROUTES if p == prod]
        out[prod] = out[[f'{prod}__{rt}__complete' for rt in rts]].any(axis=1)
        out[f'{prod}_routes'] = [';'.join(rt for rt in rts if out.at[g, f'{prod}__{rt}__complete']) for g in gids]
    if a.perturb == 'swap_origin':
        k = out.index[(out.propionate) & (out.origin == 'CEMG')][0]; out.at[k, 'origin'] = 'RF'
    out['n_but_hits'] = but_g.n_but.reindex(gids).fillna(0).astype(int).values
    out['but_best_ref'] = but_g.but_best_ref.reindex(gids).fillna('').values
    out['vfa_routes'] = ['; '.join(f'{p}:{out.at[g, p + "_routes"]}' for p in PRODUCTS if out.at[g, p]) for g in gids]

    subsets = {'all412': out.index, 'CEMG366': out.index[out.origin == 'CEMG'], 'RF46': out.index[out.origin == 'RF'],
               'HQ134': out.index[out.HQ134]}
    cnt = []
    for s, idx in subsets.items():
        for prod in PRODUCTS:
            n = int(out.loc[idx, prod].sum())
            cnt.append({'subset': s, 'n_genomes': len(idx), 'product': prod, 'route': 'any', 'n_called': n, 'pct': round(100 * n / len(idx), 1)})
            for (p, rt) in ROUTES:
                if p != prod: continue
                n = int(out.loc[idx, f'{p}__{rt}__complete'].sum())
                cnt.append({'subset': s, 'n_genomes': len(idx), 'product': prod, 'route': rt, 'n_called': n, 'pct': round(100 * n / len(idx), 1)})
    cnt = pd.DataFrame(cnt)

    agr = []
    for (prod, rt) in ROUTES:
        d = out[f'{prod}__{rt}__complete'].values; gp = out[f'{prod}__{rt}__gapseq'].values >= 0.8 - 1e-12
        tt, tf, ft, ff = int((d & gp).sum()), int((d & ~gp).sum()), int((~d & gp).sum()), int((~d & ~gp).sum())
        n = tt + tf + ft + ff; po = (tt + ff) / n; pe = ((tt + tf) * (tt + ft) + (ft + ff) * (tf + ff)) / n / n
        agr.append({'product': prod, 'route': rt, 'gapseq_pathways': ';'.join(GAPSEQ_ROUTE[(prod, rt)]),
                    'dram_complete_gapseq_ge80': tt, 'dram_complete_gapseq_lt80': tf, 'dram_incomplete_gapseq_ge80': ft,
                    'dram_incomplete_gapseq_lt80': ff, 'agreement_pct': round(100 * po, 1),
                    'cohen_kappa': round((po - pe) / (1 - pe), 3) if pe < 1 else np.nan,
                    'gapseq_median_when_called': round(float(np.median(out.loc[d, f'{prod}__{rt}__gapseq'])), 3) if d.any() else np.nan})
    agr = pd.DataFrame(agr)

    out.to_csv(os.path.join(a.out, f'vfa_calls_v15_routes{tag}.tsv'), sep='\t')
    cnt.to_csv(os.path.join(a.out, f'vfa_routes_counts{tag}.tsv'), sep='\t', index=False)
    agr.to_csv(os.path.join(a.out, f'vfa_routes_gapseq_agreement{tag}.tsv'), sep='\t', index=False)
    pd.DataFrame(step_rows).to_csv(os.path.join(a.out, f'vfa_routes_steps_long{tag}.tsv.gz'), sep='\t', index=False)
    if not a.perturb and not a.sens and a.but_pident is None:
        rule.to_csv(os.path.join(a.out, 'vfa_routes_rule_table.tsv'), sep='\t', index=False)
    print(cnt[cnt.route == 'any'].pivot(index='product', columns='subset', values='n_called').to_string())
    print(cnt.to_string(index=False))
    print(agr.to_string(index=False))

    calls = out[PRODUCTS + [f'{p}__{rt}__complete' for p, rt in ROUTES] + ['origin']].astype(str)
    digest = hashlib.md5(calls.to_csv(sep='\t').encode()).hexdigest()
    exp = cnt[['subset', 'product', 'route', 'n_called']].copy()
    exp = pd.concat([exp, pd.DataFrame([{'subset': 'per_genome_calls', 'product': 'md5', 'route': 'all', 'n_called': digest}])])
    if a.freeze and not (a.perturb or (a.sens not in ('', 'union')) or a.but_pident is not None or a.add_back or a.drop_joint_frd):
        exp.to_csv(os.path.join(a.out, f'vfa_routes_expect{tag}.tsv'), sep='\t', index=False); print('frozen; per-genome md5', digest)
    if a.expect:
        e = pd.read_csv(a.expect, sep='\t', dtype=str); x = exp.astype(str)
        m = e.merge(x, on=['subset', 'product', 'route'], how='outer', suffixes=('_expected', '_got'), indicator=True)
        bad = m[(m._merge != 'both') | (m.n_called_expected != m.n_called_got)]
        print(f'CHECK: {len(m) - len(bad)}/{len(m)} expected values reproduced')
        for _, r in bad.iterrows():
            print(f'FAIL {r.subset} {r["product"]} {r.route}: expected={r.n_called_expected} got={r.n_called_got}')
        print(f'CHECK RESULT: {"OK" if bad.empty else "FAILED"} ({len(bad)} failures)')
        sys.exit(1 if len(bad) else 0)


if __name__ == '__main__':
    main()
