#!/usr/bin/env python3
"""Genome-resolved metabolic function of the CEMG (366) and RF (46) genomes, with a prevalence check.
VFA and H2 guilds from the gapseq + DRAM pathway/module completeness consensus; hydrogenase classes from HydDB;
fibre substrates from dbCAN. Run from the project root.
Guild rules: VFA = complete pathway in BOTH DRAM & gapseq (>=80%); reductive acetogenesis = partial WLP (>=30%);
fibre sub-guilds = >=2 marker CAZy families."""
import pandas as pd, numpy as np, re, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

AN='Annotation/combined'; FIG='Manuscript_ReadBased_Draft/figures_v2'; SUP='Manuscript/SupplementaryData'
os.makedirs(SUP,exist_ok=True)
mpc=pd.read_csv(f'{AN}/mpc_rumen_guilds_per_genome.tsv',sep='\t')
pg=pd.read_csv(f'{AN}/per_genome_summary.tsv',sep='\t',dtype=str).fillna('')
fl=pd.read_csv(f'{AN}/features_long.tsv',sep='\t',dtype=str).fillna('')
hyd=pd.read_csv(f'{AN}/bugfix/hydrogenase_class_per_genome_HydDB.tsv',sep='\t')  # HydDB (Greening) hydrogenase classes
mpc['origin']=mpc['genome_id'].map(pg.set_index('genome_id')['origin'])
def genus(t):
    m=re.search(r'g__([^;]*)',t); return m.group(1) if m and m.group(1) else 'unclassified'
mpc['genus']=mpc['gtdb_taxonomy'].apply(genus)
# merge HMM hydrogenase classes
hyd['NiFe123']=hyd[['NiFe_grp1_uptake','NiFe_grp2','NiFe_grp3']].sum(axis=1)
for col in ['FeFe','NiFe123','NiFe_grp4_Ech']: mpc[f'hh_{col}']=mpc.genome_id.map(hyd.set_index('genome_id')[col]).fillna(0)
mpc['hydrogenase']=mpc[['hh_FeFe','hh_NiFe123','hh_NiFe_grp4_Ech']].sum(axis=1)>=1

# ---- MPC guild flags ----
def cons(p): return (mpc[f'{p}_DRAM']>=0.8)&(mpc[f'{p}_gapseq']>=0.8)
mpc['acetate']=cons('acetate'); mpc['propionate']=cons('propionate'); mpc['butyrate']=cons('butyrate')
mpc['acetogenesis']=(mpc['WLP_DRAM']>=0.3)|(mpc['WLP_gapseq']>=0.3)

# ---- dbCAN fibre sub-guilds ----
caz=fl[fl['tool']=='dbcan'][['genome_id','product']].copy()
caz['fam']=caz['product'].apply(lambda s:set(re.findall(r'(?:GH|PL|CE|CBM|AA)\d+',s)))
gfam={g:set().union(*v['fam']) if len(v) else set() for g,v in caz.groupby('genome_id')}
CELL={'GH5','GH9','GH44','GH48','GH8','GH6','GH45'}; HEMI={'GH10','GH11','GH43','GH51','GH54','GH67','GH115','GH120','GH26','GH53'}
PECT={'GH28','PL1','PL9','PL10','PL11','CE8','CE12'}; STAR={'GH13','GH15','GH31','GH97','GH77','GH57'}
def nhit(g,fs): return len(gfam.get(g,set())&fs)
mpc['cellulolytic']=mpc.genome_id.apply(lambda g:nhit(g,CELL)>=2)
mpc['hemicellulolytic']=mpc.genome_id.apply(lambda g:nhit(g,HEMI)>=2)
mpc['pectinolytic']=mpc.genome_id.apply(lambda g:nhit(g,PECT)>=2)
mpc['amylolytic']=mpc.genome_id.apply(lambda g:nhit(g,STAR)>=2)
mpc['fibrolytic']=mpc[['cellulolytic','hemicellulolytic','pectinolytic']].any(axis=1)
mpc.to_csv(f'{SUP}/SuppTable_functional_guilds_per_genome.tsv',sep='\t',index=False)

nC=(mpc.origin=='CEMG').sum(); nR=(mpc.origin=='RF').sum()
guilds=['fibrolytic','acetate','acetogenesis','propionate','butyrate','hydrogenase']
glab={'fibrolytic':'Fibrolytic\n(CAZy)','acetate':'Acetate\n(complete)','acetogenesis':'Partial WLP\n(1-C; none\ncomplete)',
      'propionate':'Propionate\n(complete)','butyrate':'Butyrate\n(complete)','hydrogenase':'Hydrogenase\n(H$_2$ cycling)'}
cntC=[int(mpc[(mpc.origin=='CEMG')&mpc[g]].shape[0]) for g in guilds]
cntR=[int(mpc[(mpc.origin=='RF')&mpc[g]].shape[0]) for g in guilds]
pctC=[100*c/nC for c in cntC]; pctR=[100*c/nR for c in cntR]

CEM='#1b9e4b'; RFc='#d1620a'
plt.rcParams.update({'font.size':10.5,'savefig.dpi':200,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(15,10.7)); gsp=fig.add_gridspec(2,2,height_ratios=[1,1.12],hspace=0.46,wspace=0.24)
xs=np.arange(len(guilds)); w=0.38

a=fig.add_subplot(gsp[0,0])
a.bar(xs-w/2,cntC,w,color=CEM,label=f'CEMG MAGs (n={nC})',edgecolor='white')
a.bar(xs+w/2,cntR,w,color=RFc,label=f'RF MAGs (n={nR})',edgecolor='white')
for i in xs: a.text(i-w/2,cntC[i]+2,cntC[i],ha='center',fontsize=8); a.text(i+w/2,cntR[i]+2,cntR[i],ha='center',fontsize=8)
a.set_xticks(xs); a.set_xticklabels([glab[g] for g in guilds],fontsize=7.6)
a.set_ylabel('genome-resolved carriers (n MAGs)'); a.set_ylim(0,max(cntC)*1.18)
a.set_title('A. Metabolic-guild carriers recovered as genomes',fontweight='bold',loc='left',fontsize=11)
a.legend(fontsize=8.5,frameon=False,loc='upper right')

b=fig.add_subplot(gsp[0,1])
b.bar(xs-w/2,pctC,w,color=CEM,edgecolor='white'); b.bar(xs+w/2,pctR,w,color=RFc,edgecolor='white')
for i in xs: b.text(i-w/2,pctC[i]+1.4,f'{pctC[i]:.0f}',ha='center',fontsize=8); b.text(i+w/2,pctR[i]+1.4,f'{pctR[i]:.0f}',ha='center',fontsize=8)
b.set_xticks(xs); b.set_xticklabels([glab[g] for g in guilds],fontsize=7.6)
b.set_ylabel('% of catalogue MAGs'); b.set_ylim(0,max(pctC+pctR)*1.22)
b.set_title('B. Guild prevalence (composition bias-check)',fontweight='bold',loc='left',fontsize=11)

# C hydrogenase class by rumen genus
c=fig.add_subplot(gsp[1,0])
RUMEN={'Butyrivibrio','Pseudobutyrivibrio','Selenomonas_A','Selenomonas','Schwartzia','Veillonella','Desulfovibrio',
 'Denitrobacterium','Pyramidobacter','Petrimonas','Lachnocurva','Anaerovibrio','Megasphaera','Succiniclasticum',
 'Mitsuokella','Dialister','Prevotella','Bacteroides','Fibrobacter','Ruminococcus'}
cemg=mpc[mpc.origin=='CEMG']
cand=cemg[cemg.hydrogenase & cemg.genus.isin(RUMEN)]
topg=cand.genus.value_counts().head(11)[::-1]
classes=[('hh_NiFe_grp4_Ech','Ech / [NiFe] group-4','#b07aa1'),('hh_NiFe123','[NiFe] groups 1–3','#4e79a7'),('hh_FeFe','[FeFe]','#59a14f')]
yy=np.arange(len(topg)); left=np.zeros(len(topg))
for col,lab,cc in classes:
    vals=[int((cemg[(cemg.genus==gn)][col]>=1).sum()) for gn in topg.index]
    c.barh(yy,vals,left=left,color=cc,label=lab,edgecolor='white',height=0.72); left=left+vals
c.set_yticks(yy); c.set_yticklabels([g.replace('_',' ') for g in topg.index],fontsize=8.5,style='italic')
c.set_xlabel('genomes carrying hydrogenase (by class)')
c.set_title('C. Hydrogenase classes in recovered rumen fermenters (HydDB)',fontweight='bold',loc='left',fontsize=10)
c.legend(fontsize=8,frameon=False,loc='lower right',title='hydrogenase class',title_fontsize=8)

# D fibre substrate (dbCAN)
d=fig.add_subplot(gsp[1,1])
fib=['cellulolytic','hemicellulolytic','pectinolytic','amylolytic']
flab={'cellulolytic':'Cellulose','hemicellulolytic':'Hemicellulose\n(xylan/mannan)','pectinolytic':'Pectin','amylolytic':'Starch'}
fC=[int(mpc[(mpc.origin=='CEMG')&mpc[f]].shape[0]) for f in fib]; fR=[int(mpc[(mpc.origin=='RF')&mpc[f]].shape[0]) for f in fib]
xs2=np.arange(len(fib))
d.bar(xs2-w/2,fC,w,color=CEM,edgecolor='white',label=f'CEMG (n={nC})'); d.bar(xs2+w/2,fR,w,color=RFc,edgecolor='white',label=f'RF (n={nR})')
for i in xs2: d.text(i-w/2,fC[i]+1.5,fC[i],ha='center',fontsize=8); d.text(i+w/2,fR[i]+1.5,fR[i],ha='center',fontsize=8)
d.set_xticks(xs2); d.set_xticklabels([flab[f] for f in fib],fontsize=8.5)
d.set_ylabel('genome-resolved carriers (n MAGs)'); d.set_ylim(0,max(fC)*1.2)
d.set_title('D. Fibre-degrader genomes by substrate (dbCAN)',fontweight='bold',loc='left',fontsize=10.5)
d.legend(fontsize=8.5,frameon=False,loc='upper right')

fig.suptitle('Genome-resolved fibre, VFA and hydrogen metabolism (enrichment vs direct-digesta genomes)',fontsize=12,fontweight='bold',y=0.995)
for ext in ['png','pdf']: plt.savefig(f'{FIG}/Fig15_functional_potential.{ext}',bbox_inches='tight')
plt.close()
print("Fig15/Fig6 (MPC) written. CEMG/RF carriers:")
for g,cc,rr,pc,pr in zip(guilds,cntC,cntR,pctC,pctR): print(f"  {g:14s} CEMG {cc:3d}({pc:3.0f}%) RF {rr:2d}({pr:3.0f}%)")
