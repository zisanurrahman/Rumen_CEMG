import os  # added: paths come from environment variables set by config.sh
#!/usr/bin/env python3
"""Fig S9 — per-medium read classification vs the public-only rumen Kraken2 DB (GAP E).
Classification tracks media selectivity: complex media enrich novel/uncultured taxa (low classification),
minimal single-substrate fibre media select well-characterised specialists (high classification).
Run from figures_v2/scripts/."""
import pandas as pd, numpy as np, re
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RB=os.path.expandvars('${ANALYSIS_DIR}/ReadBased')
OUT=os.path.expandvars('${ANALYSIS_DIR}/Manuscript_ReadBased_Draft/figures_v2')
d=pd.read_csv(f'{RB}/public_kraken/classification_rates.tsv',sep='\t',header=None,names=['sample','type','pct'])
cemg=d[d.type=='CEMG'].copy(); rf=d[d.type=='RF']
cemg['medium']=cemg['sample'].str.replace(r'^C\d+_','',regex=True)
med=cemg.groupby('medium')['pct'].mean().sort_values()
rf_mean=rf['pct'].mean()
# Fig. S3; colour by media class
fibre={'M9_cellulose','M9_inulin','M9_xylan'}
cols=['#1b9e4b' if m in fibre else '#d1620a' for m in med.index]
plt.rcParams.update({'font.size':10.5,'savefig.dpi':200,'font.family':'DejaVu Sans'})
fig,ax=plt.subplots(figsize=(9,5.2))
y=np.arange(len(med))
ax.barh(y,med.values,color=cols,edgecolor='white')
for i,v in enumerate(med.values): ax.text(v+1,i,f'{v:.0f}%',va='center',fontsize=8.5)
ax.axvline(rf_mean,ls='--',color='#2980b9',lw=1.6)
ax.text(rf_mean+0.5,len(med)-0.4,f'RF mean {rf_mean:.0f}%',color='#2980b9',fontsize=8.5,rotation=90,va='top')
ax.set_yticks(y); ax.set_yticklabels([m.replace('_',' ') for m in med.index],fontsize=9)
ax.set_xlabel('% reads classified vs public-only rumen DB (mean across cows)'); ax.set_xlim(0,100)
ax.set_title('Per-medium classification tracks media selectivity',fontweight='bold',loc='left',fontsize=11.5)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor='#1b9e4b',label='minimal single-substrate fibre media'),
                   Patch(facecolor='#d1620a',label='complex / rich media')],fontsize=8.5,frameon=False,loc='lower right')
ax.text(0.5,-0.16,'Complex media enrich novel/uncultured taxa (low classification); minimal fibre media select well-characterised specialists',
        transform=ax.transAxes,ha='center',fontsize=8,style='italic',color='#555')
plt.tight_layout()
for ext in ['png','pdf']: plt.savefig(f'{OUT}/FigS9_permedia_classification.{ext}',bbox_inches='tight')
plt.close(); print('Fig S9 written. RF mean',round(rf_mean,1))
