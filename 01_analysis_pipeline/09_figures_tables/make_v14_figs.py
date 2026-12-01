#!/usr/bin/env python3
# Earlier versions of Figs 2, 3D, 5 and S11 (matplotlib).
import csv, re, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from collections import Counter
RC=os.path.expandvars("${ANALYSIS_DIR}")
DATA=f"{RC}/Manuscript/coauthor_revision_2026-08/data"
OUT=f"{RC}/Manuscript/coauthor_revision_2026-08/figures"; os.makedirs(OUT,exist_ok=True)
CEM='#1b9e4b'; RFc='#d1620a'; SH='#9e9e9e'
plt.rcParams.update({'font.size':10,'savefig.dpi':200,'font.family':'DejaVu Sans'})
def sv(fig,name):
    for e in ('png','pdf'): fig.savefig(f"{OUT}/{name}.{e}",bbox_inches='tight')
    plt.close(fig)
f=lambda x:(float(x) if x not in ('','NA',None) else 0.0)

M=list(csv.DictReader(open(f"{RC}/Manuscript/v12/source_data/RumenCEMG_412reps_master.tsv"),delimiter='\t'))
for r in M:
    r['comp']=f(r['checkm2_completeness']); r['cont']=f(r['checkm2_contamination'])
    r['nov']=r['novel_vs_3refs'].strip().lower()=='y'
cem=[r for r in M if r['origin']=='CEMG']; rf=[r for r in M if r['origin']=='RF']

# ===== FIG 2 : catalogue + quality =====
fig=plt.figure(figsize=(15,9)); gs=fig.add_gridspec(2,3,hspace=0.40,wspace=0.32)
a=fig.add_subplot(gs[0,0])
a.scatter([r['comp'] for r in cem],[r['cont'] for r in cem],s=14,c=CEM,alpha=.6,label=f'CEMG (n={len(cem)})',edgecolors='none')
a.scatter([r['comp'] for r in rf],[r['cont'] for r in rf],s=18,c=RFc,alpha=.75,label=f'RF (n={len(rf)})',edgecolors='none')
a.axhline(5,ls=':',c='#888',lw=1); a.axvline(90,ls=':',c='#888',lw=1)
a.set_xlabel('completeness (%)'); a.set_ylabel('contamination (%)'); a.set_ylim(0,10.5)
a.set_title('A  Genome completeness vs contamination',fontweight='bold',loc='left',fontsize=10.5)
a.legend(fontsize=8,frameon=False,loc='upper left')
b=fig.add_subplot(gs[0,1])
def frac(sub,c,ct): return 100*sum(1 for r in sub if r['comp']>=c and r['cont']<=ct)/len(sub)
tiers=['high-quality\n(≥90%, ≤5%)','near-complete\n(≥95%, ≤5%)']
cv=[frac(cem,90,5),frac(cem,95,5)]; rv=[frac(rf,90,5),frac(rf,95,5)]
x=np.arange(2); w=.36
b.bar(x-w/2,cv,w,color=CEM,label='CEMG'); b.bar(x+w/2,rv,w,color=RFc,label='RF')
for i in x: b.text(i-w/2,cv[i]+1,f'{cv[i]:.0f}%',ha='center',fontsize=8); b.text(i+w/2,rv[i]+1,f'{rv[i]:.0f}%',ha='center',fontsize=8)
b.set_xticks(x); b.set_xticklabels(tiers,fontsize=8.5); b.set_ylabel('% of genomes'); b.set_ylim(0,60)
b.set_title('B  Genome quality tiers',fontweight='bold',loc='left',fontsize=10.5); b.legend(fontsize=8,frameon=False)
c=fig.add_subplot(gs[0,2])
c.bar([0,1],[2.8,82],color=[CEM,RFc],width=.6)
for i,v in zip([0,1],[2.8,82]): c.text(i,v*1.05,f'{v:g}M',ha='center',fontsize=9,fontweight='bold')
c.set_yscale('log'); c.set_xticks([0,1]); c.set_xticklabels(['CEMG','RF']); c.set_ylabel('read pairs per HQ genome (millions, log)')
c.set_title('C  Sequencing effort per HQ genome',fontweight='bold',loc='left',fontsize=10.5); c.set_ylim(1,200)
d=fig.add_subplot(gs[1,0])
ph=Counter()
for r in M:
    m=re.search(r'p__([^;]*)',r['gtdb_taxonomy']); ph[m.group(1) if m and m.group(1) else 'unclassified']+=1
top=ph.most_common(6); others=sum(ph.values())-sum(n for _,n in top)
labels=[k for k,_ in top]+['other']; vals=[n for _,n in top]+[others]
d.barh(range(len(labels))[::-1],vals,color='#4e79a7')
d.set_yticks(range(len(labels))[::-1]); d.set_yticklabels(labels,fontsize=8.5,style='italic')
for i,v in zip(range(len(labels))[::-1],vals): d.text(v+3,i,str(v),va='center',fontsize=7.5)
d.set_xlabel('genomes'); d.set_title('D  Phylum composition (412 reps)',fontweight='bold',loc='left',fontsize=10.5)
e=fig.add_subplot(gs[1,1])
def novtier(cmin,cmax=5):
    sub=[r for r in M if r['comp']>=cmin and r['cont']<=cmax] if cmin<100 else [r for r in M if r['comp']==100]
    return len(sub),100*sum(r['nov'] for r in sub)/len(sub)
labs=['all\n(412)','HQ ≥90%\n(171)','near-compl\n≥95% (142)','complete\n100% (39)']
pv=[100*sum(r['nov'] for r in M)/412,novtier(90)[1],novtier(95)[1],novtier(100)[1]]
e.bar(range(4),pv,color=['#9ecae1','#6baed6','#3182bd','#08519c'])
for i,v in enumerate(pv): e.text(i,v+1.2,f'{v:.1f}%',ha='center',fontsize=8.5,fontweight='bold')
e.set_xticks(range(4)); e.set_xticklabels(labs,fontsize=8); e.set_ylabel('% novel vs rumen collections'); e.set_ylim(0,92)
e.set_title('E  Novelty rises with genome quality',fontweight='bold',loc='left',fontsize=10.5)
fp=fig.add_subplot(gs[1,2]); cc={}
for r in csv.DictReader(open(f"{RC}/Manuscript/v12/source_data/Fig5_crosscatalogue_quality_summary.tsv"),delimiter='\t'):
    if r['basis']=='>=80%': cc[r['catalogue'].split(' (')[0].split(' ')[0]]=(f(r['pct_HQ']),f(r['pct_near_complete']))
order=['CEMG','MGnify','RUG','Anderson','Hungate1000']
hq=[cc.get(k,(0,0))[0] for k in order]; nc=[cc.get(k,(0,0))[1] for k in order]; xx=np.arange(len(order))
fp.bar(xx-w/2,hq,w,color='#2c7fb5',label='high-quality'); fp.bar(xx+w/2,nc,w,color='#7fcdbb',label='near-complete')
fp.set_xticks(xx); fp.set_xticklabels(order,fontsize=7.5,rotation=25,ha='right'); fp.set_ylabel('% of ≥80%-complete genomes')
fp.set_title('F  Quality vs published collections (≥80% tier)',fontweight='bold',loc='left',fontsize=10); fp.legend(fontsize=8,frameon=False)
sv(fig,'Fig2_catalogue_quality'); print("Fig2 done")

# ===== FIG 3D : media -> guild (RF column dropped) =====
rows=list(csv.DictReader(open(f"{DATA}/cazyme_guild_by_medium.tsv"),delimiter='\t'))
guilds=['cellulolytic','hemicellulolytic','pectinolytic','amylolytic']
guild_lbl={'cellulolytic':'cellulose','hemicellulolytic':'hemicellulose','pectinolytic':'pectin','amylolytic':'starch'}
allmed={r['medium'] for r in rows if r['medium'].upper()!='RF'}          # drop RF
order_m=['M9_cellulose','M9_xylan','M9_inulin','CBA','FAA','FAA_b','PEA','BHI','YCFAG','RM02','GIFU']
media=[m for m in order_m if m in allmed]+[m for m in sorted(allmed) if m not in order_m]
Mtx=np.zeros((len(guilds),len(media)))
for i,g in enumerate(guilds):
    for j,md in enumerate(media):
        for r in rows:
            if r['guild']==g and r['medium']==md: Mtx[i,j]=f(r['pct_guild_detected'])
fig,ax=plt.subplots(figsize=(11,3.6)); fig.subplots_adjust(top=0.80,left=0.12,bottom=0.24)
im=ax.imshow(Mtx,aspect='auto',cmap='YlGnBu',vmin=0,vmax=100)
ax.set_xticks(range(len(media))); ax.set_xticklabels(media,rotation=40,ha='right',fontsize=8.5)
ax.set_yticks(range(len(guilds))); ax.set_yticklabels([guild_lbl[g] for g in guilds],fontsize=9)
for i in range(len(guilds)):
    for j in range(len(media)):
        ax.text(j,i,f'{Mtx[i,j]:.0f}',ha='center',va='center',fontsize=7.5,color='white' if Mtx[i,j]>55 else '#333')
ax.axvline(2.5,color='#d1620a',lw=2.4)  # left of line = defined M9 fibre media; right = rich/complex media
cb=fig.colorbar(im,ax=ax,fraction=0.024,pad=0.015); cb.set_label('% of guild genomes detected',fontsize=8)
ax.set_title('Fibre guilds are enriched on the defined M9 media (left of red line)\n(% of each fibre guild detected per medium; RF excluded, reference is 89% culture-derived)',
             fontweight='bold',fontsize=9.5,loc='left',pad=8)
sv(fig,'Fig3D_media_guild'); print("Fig3D done")

# ===== FIG 5 : virome  (panels A,B,C,D in reading order) =====
vd=list(csv.DictReader(open(f"{DATA}/virome_depth_normalized_richness.tsv"),delimiter='\t'))
import statistics as st
cemv=[f(r['cemg_median_per_plate_subsampled']) for r in vd]; rfv=[f(r['rf_vOTUs_subsampled']) for r in vd]
med_cem=st.median(cemv); med_rf=st.median(rfv)
fig,ax=plt.subplots(2,2,figsize=(14,10)); fig.subplots_adjust(hspace=0.36,wspace=0.26,top=0.94)
# A membership (top-left)
a=ax[0,0]; segs=[('CEMG-only',25472,62.2,CEM),('RF-only',15443,37.7,RFc),('shared',52,0.1,SH)]; left=0
for nm,n,p,col in segs:
    a.barh(0,p,left=left,color=col,edgecolor='white',height=.5)
    if p>3: a.text(left+p/2,0,f'{nm}\n{n:,}\n({p:.1f}%)',ha='center',va='center',color='white',fontsize=10,fontweight='bold')
    left+=p
a.annotate('shared 52 (0.1%)',xy=(62.2,0.02),xytext=(48,0.45),fontsize=8.5,ha='center',arrowprops=dict(arrowstyle='->',color='#333',lw=1))
a.set_xlim(0,100); a.set_ylim(-.6,.75); a.set_yticks([]); a.set_xlabel('% of combined vOTU catalogue (40,967)')
a.set_title('A  Combined viral catalogue membership (near-disjoint)',fontweight='bold',loc='left',fontsize=10.5)
# B equal-depth richness (top-right) - the reversal
b=ax[0,1]; xb=np.arange(len(vd))
b.bar(xb-0.2,cemv,0.4,color=CEM,label='CEMG (per plate)'); b.bar(xb+0.2,rfv,0.4,color=RFc,label='RF (per library)')
b.set_xticks(xb); b.set_xticklabels([r['cow'] for r in vd],fontsize=8); b.set_ylabel('vOTUs at 3M read pairs (equal depth)')
b.set_ylim(0,1750); b.legend(fontsize=8,frameon=False,loc='upper left')
b.set_title(f'B  At equal depth, CEMG > RF in 9/9 cows (median {med_cem:.0f} vs {med_rf:.0f})',fontweight='bold',loc='left',fontsize=9.7)
b.text(0.99,0.97,'reverses the raw per-sample\ncomparison (RF libraries 2–5× deeper)',transform=b.transAxes,ha='right',va='top',fontsize=7.8,bbox=dict(boxstyle='round,pad=0.3',fc='#f4f4f4',ec='#ccc'))
# C host links (bottom-left)
c=ax[1,0]; cats=['Direct: prophage\nin host bin','Direct: CRISPR spacer\n→ host bin','Predicted: iPHoP\n(external DB)']; vals=[48,365,13031]; colr=['#2c7fb5','#41b6c4','#c7c7c7']
c.barh([2,1,0],vals,color=colr,edgecolor='white',height=.62)
c.text(48*1.15,2,'48',va='center',fontsize=10,fontweight='bold'); c.text(365*1.15,1,'365',va='center',fontsize=10,fontweight='bold'); c.text(1.4,0,'13,031',va='center',color='white',fontsize=10,fontweight='bold')
c.set_yticks([2,1,0]); c.set_yticklabels(cats,fontsize=9); c.set_xscale('log'); c.set_xlim(1,30000); c.set_xlabel('vOTUs with a host call (log)')
c.set_title('C  Virus–host links by evidence type (413 direct)',fontweight='bold',loc='left',fontsize=10.5)
# D lifestyle (bottom-right)
d=ax[1,1]; g=['CEMG\n(n=290)','RF\n(n=68)']; tmp=[57.2,50.0]; vir=[42.8,50.0]; xg=np.arange(2)
d.bar(xg,tmp,color='#6a51a3',label='temperate'); d.bar(xg,vir,bottom=tmp,color='#fdae6b',label='virulent')
for i,(t,v) in enumerate(zip(tmp,vir)): d.text(i,t/2,f'{t:.0f}%',ha='center',va='center',color='white',fontweight='bold'); d.text(i,t+v/2,f'{v:.0f}%',ha='center',va='center',color='#333',fontweight='bold')
d.set_xticks(xg); d.set_xticklabels(g,fontsize=9.5); d.set_ylim(0,100); d.set_ylabel('% of CheckV≥Medium vOTUs (not formally tested)')
d.set_title('D  Predicted phage lifestyle',fontweight='bold',loc='left',fontsize=10.5); d.legend(fontsize=8,frameon=False,loc='upper right')
sv(fig,'Fig5_virome'); print("Fig5 done")

# ===== FIG S11 : FBA =====
fig,ax=plt.subplots(1,3,figsize=(15,4.4)); fig.subplots_adjust(wspace=0.32,top=0.86,bottom=0.24)
p=ax[0]; prod=['acetate','propionate','butyrate']; marker=[90,6,8]; fba=[57,46,20]; xp=np.arange(3)
p.bar(xp-0.2,marker,0.4,color='#bdbdbd',label='marker module ≥0.8'); p.bar(xp+0.2,fba,0.4,color='#238b45',label='FBA defensible capacity')
for i in xp: p.text(i-0.2,marker[i]+1.5,f'{marker[i]}%',ha='center',fontsize=8); p.text(i+0.2,fba[i]+1.5,f'{fba[i]}%',ha='center',fontsize=8)
p.set_xticks(xp); p.set_xticklabels(prod); p.set_ylabel('% of 134 high-quality genomes'); p.set_ylim(0,100)
p.set_title('a  Markers under-call propionate ~7.8×',fontweight='bold',loc='left',fontsize=10); p.legend(fontsize=7.5,frameon=False,loc='upper right')
p.text(1,52,'7.8×',fontsize=11,color='#238b45',fontweight='bold',ha='center')   # no leader line
p.text(2,-14,'butyrate: 51% of models not assessable\n(no butyrate exchange)',fontsize=7,ha='center',color='#666')
vr=ax[1]; vr.bar([0,1,2],[105,33,167],color=['#238b45','#d1620a','#bdbdbd'])
for i,v in zip([0,1,2],[105,33,167]): vr.text(i,v+3,str(v),ha='center',fontsize=9,fontweight='bold')
vr.set_xticks([0,1,2]); vr.set_xticklabels(['recovered\n(TP)','missed\n(FN)','extra capacity\n(FP)'],fontsize=8.5)
vr.set_ylabel('predictions (81 reference MAGs)'); vr.set_ylim(0,185)
vr.set_title('b  Validation: recall 0.76, precision 0.39',fontweight='bold',loc='left',fontsize=10)
vr.text(1,168,'FBA reports capacity, so\nhigh FP is expected',fontsize=7.2,ha='center',color='#666')
sb=list(csv.DictReader(open(f"{DATA}/p3_substrate_breadth.tsv"),delimiter='\t'))
conds=['cellobiose_glucose','xylose_arabinose','pectin_sugars','maltose_dextrin','mixed','protein_only','xf_lactate','xf_ethanol','xf_succinate','xf_glycerol']
gap=[r for r in sb if r['variant']=='M-gap']; tot=len(gap)
pct=[100*sum(1 for r in gap if r.get(cd,'0')=='1')/tot for cd in conds]
cl={'cellobiose_glucose':'cellobiose/glucose','xylose_arabinose':'xylose/arabinose','pectin_sugars':'pectin sugars','maltose_dextrin':'maltose/dextrin','mixed':'mixed','protein_only':'amino acids','xf_lactate':'lactate','xf_ethanol':'ethanol','xf_succinate':'succinate','xf_glycerol':'glycerol'}
oi=np.argsort(pct)[::-1]
sb2=ax[2]; sb2.barh([cl[conds[i]] for i in oi][::-1],[pct[i] for i in oi][::-1],color='#3182bd')
sb2.set_xlabel('% of models predicted to use substrate'); sb2.set_title('c  Predicted substrate breadth (defined conditions)',fontweight='bold',loc='left',fontsize=10)
sb2.tick_params(labelsize=8.5)
sv(fig,'FigS11_fba'); print("FigS11 done")
print("ALL FIGURES DONE ->", OUT)
