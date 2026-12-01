#!/usr/bin/env python3
"""MAG-quality figures and supplementary tables: CEMG vs published rumen MAG catalogues.
Shows whole-collection fractions and a matched >=80%-complete tier. Run from the project root."""
import pandas as pd, numpy as np, glob, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
SUP='Manuscript/SupplementaryData'; FIG='Manuscript_ReadBased_Draft/figures_v2'; os.makedirs(SUP,exist_ok=True)
m={'anderson':'Anderson 2021','mgnify':'MGnify','rug':'RUG (Stewart 2019)','hungate':'Hungate1000 (isolates)'}
fr=[]
for f in glob.glob('Catalog/quality_benchmark/per_catalogue_checkm2/*_quality_report.tsv'):
    d=pd.read_csv(f,sep='\t'); k=os.path.basename(f).split('_')[0]
    fr.append(pd.DataFrame({'catalogue':m.get(k,k),'genome':d['Name'],'completeness':d['Completeness'],'contamination':d['Contamination']}))
rep=pd.read_csv('Catalog/RumenCEMG_412reps_master.tsv',sep='\t')
fr.append(pd.DataFrame({'catalogue':'CEMG (this study)','genome':rep['genome_id'],'completeness':rep['checkm2_completeness'],'contamination':rep['checkm2_contamination']}))
allg=pd.concat(fr,ignore_index=True); allg['unit']='species-representative MAG'
allg.loc[allg.catalogue.str.startswith('Hungate'),'unit']='cultured isolate'
allg.to_csv(f'{SUP}/SuppTable_MAGquality_per_genome.tsv',sep='\t',index=False)
order=['CEMG (this study)','MGnify','RUG (Stewart 2019)','Anderson 2021','Hungate1000 (isolates)']
# summary at entire / >=50 / >=80
rows=[]
for c in order:
    for floor,lbl in [(0,'entire collection'),(50,'>=50%'),(80,'>=80%')]:
        d=allg[(allg.catalogue==c)&(allg.completeness>=floor)]
        rows.append(dict(catalogue=c,basis=lbl,n=len(d),median_completeness=round(d.completeness.median(),2),
            median_contamination=round(d.contamination.median(),2),
            pct_HQ=round(((d.completeness>=90)&(d.contamination<=5)).mean()*100,1),
            pct_near_complete=round(((d.completeness>=95)&(d.contamination<=5)).mean()*100,1)))
pd.DataFrame(rows).to_csv(f'{SUP}/SuppTable_MAGquality_summary_by_floor.tsv',sep='\t',index=False)

cols={'CEMG (this study)':'#1b9e4b','MGnify':'#4e79a7','RUG (Stewart 2019)':'#6c8ebf','Anderson 2021':'#8fa8c8','Hungate1000 (isolates)':'#999999'}
lab={'CEMG (this study)':'CEMG\n(this study)','MGnify':'MGnify','RUG (Stewart 2019)':'RUG\n(Stewart 2019)','Anderson 2021':'Anderson\n2021','Hungate1000 (isolates)':'Hungate1000\n(isolates)'}
def hqnc(c,floor):
    d=allg[(allg.catalogue==c)&(allg.completeness>=floor)]
    return ((d.completeness>=90)&(d.contamination<=5)).mean()*100,((d.completeness>=95)&(d.contamination<=5)).mean()*100,len(d)
plt.rcParams.update({'font.size':11,'savefig.dpi':200,'font.family':'DejaVu Sans'}); xs=range(len(order)); w=0.38
fig,ax=plt.subplots(2,2,figsize=(14.5,10))
# A whole-collection fractions
def fracpanel(a,floor,title,note):
    hq=[hqnc(c,floor)[0] for c in order]; nc=[hqnc(c,floor)[1] for c in order]; nn=[hqnc(c,floor)[2] for c in order]
    a.bar([i-w/2 for i in xs],hq,w,color=[cols[c] for c in order],edgecolor='white')
    a.bar([i+w/2 for i in xs],nc,w,color=[cols[c] for c in order],alpha=.5,hatch='//',edgecolor='white')
    for i in xs: a.text(i-w/2,hq[i]+1.5,f'{hq[i]:.0f}',ha='center',fontsize=8); a.text(i+w/2,nc[i]+1.5,f'{nc[i]:.0f}',ha='center',fontsize=8)
    a.axvline(3.5,color='#bbb',ls='--',lw=1); a.set_ylim(0,108); a.set_xticks(list(xs)); a.set_xticklabels([lab[c] for c in order],fontsize=8.5)
    a.set_ylabel('% of MAGs (isolates for Hungate)'); a.set_title(title,fontweight='bold',loc='left',fontsize=11)
    a.text(0.5,0.9,note,transform=a.transAxes,ha='center',fontsize=8,style='italic',color='#555')
fracpanel(ax[0,0],0,'A. Whole collection','denominator = every MAG in each catalogue')
ax[0,0].legend([Patch(facecolor='#555'),Patch(facecolor='#555',alpha=.5,hatch='//')],
   ['high-quality (≥90% compl., ≤5% cont.)','near-complete (≥95% compl., ≤5% cont.)'],fontsize=8,frameon=False,loc='upper left',bbox_to_anchor=(0.0,0.86))
fracpanel(ax[0,1],80,'B. Matched ≥80%-complete tier','among comparably-complete MAGs')
# C completeness distribution (>=80 tier)
q=allg[allg.completeness>=80]; sub=lambda c:q[q.catalogue==c]
vp=ax[1,0].violinplot([sub(c).completeness.values for c in order],positions=list(xs),showmedians=False,showextrema=False,widths=0.85)
for i,b in enumerate(vp['bodies']): b.set_facecolor(cols[order[i]]); b.set_alpha(.85); b.set_edgecolor('white')
for i,c in enumerate(order):
    md=np.median(sub(c).completeness); ax[1,0].hlines(md,i-.32,i+.32,color='k',lw=2); ax[1,0].text(i,md-0.8,f'{md:.1f}',ha='center',va='top',fontsize=8,fontweight='bold')
for i,c in enumerate(order): ax[1,0].text(i,100.6,f'n={len(sub(c))}',ha='center',fontsize=7,color='#333')
ax[1,0].axvline(3.5,color='#bbb',ls='--',lw=1); ax[1,0].set_ylim(77.5,102); ax[1,0].set_ylabel('MAG completeness (%)')
ax[1,0].set_xticks(list(xs)); ax[1,0].set_xticklabels([lab[c] for c in order],fontsize=8.5); ax[1,0].set_title('C. Completeness of ≥80% MAGs',fontweight='bold',loc='left',fontsize=11)
ax[1,0].text(1.5,78.2,'metagenome-assembled',ha='center',fontsize=8,color='#555',style='italic'); ax[1,0].text(4,78.2,'isolates',ha='center',fontsize=8,color='#555',style='italic')
# D contamination (>=80)
cd=[np.clip(sub(c).contamination.values,0,10) for c in order]
bp=ax[1,1].boxplot(cd,positions=list(xs),widths=0.6,patch_artist=True,showfliers=False)
for i,b in enumerate(bp['boxes']): b.set_facecolor(cols[order[i]]); b.set_alpha(.85)
for md in bp['medians']: md.set_color('k')
ax[1,1].axvline(3.5,color='#bbb',ls='--',lw=1); ax[1,1].set_ylim(0,6); ax[1,1].set_xticks(list(xs)); ax[1,1].set_xticklabels([lab[c] for c in order],fontsize=8.5)
ax[1,1].set_ylabel('contamination (%)'); ax[1,1].set_title('D. Contamination (≥80% MAGs)',fontweight='bold',loc='left',fontsize=11)
fig.suptitle('Genome quality of the CEMG rumen catalogue vs published rumen MAG catalogues (species-representative MAGs; uniform CheckM2 v1.0.2)',fontsize=11.5,fontweight='bold',y=1.0)
plt.tight_layout()
for ext in ['png','pdf']: plt.savefig(f'{FIG}/Fig14_MAGquality_crosscatalogue.{ext}',bbox_inches='tight')
plt.close()
print("Fig14 (2x2: whole-collection A + matched-tier B + dist C + contam D) + supp tables written.")
print("whole-collection: CEMG HQ",round(hqnc('CEMG (this study)',0)[0]),"NC",round(hqnc('CEMG (this study)',0)[1]),"| MGnify HQ",round(hqnc('MGnify',0)[0]),"NC",round(hqnc('MGnify',0)[1]))
