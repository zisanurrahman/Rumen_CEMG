#!/usr/bin/env python3
# Stand-alone draft of Fig 6B-C: media enrichment of fibre CAZyme families (A) and their
# carrier taxa at GTDB-family rank (B). Metric = log2 enrichment vs each medium's overall detection rate (controls
# for the ~4.5x depth/yield difference across media that HIDES the effect in absolute %). Detection = carrier
# present in >=2 of a medium's libraries (>=2 cows). Families with <20 carriers and taxa with <10 genomes dropped.
# Stacked heatmaps, shared media x-axis, one colourbar; guild/phylum gutters; text in caption. Carriage != activity.
import csv, os, re, math
from collections import defaultdict
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact
RC=os.path.expandvars("${ANALYSIS_DIR}")
D=f"{RC}/Manuscript/coauthor_revision_2026-08/data"; OUT=f"{RC}/Manuscript/coauthor_revision_2026-08/figures"
plt.rcParams.update({'font.size':8,'savefig.dpi':220,'font.family':'DejaVu Sans'})
M9=['M9_cellulose','M9_xylan','M9_inulin']
RICH=['FAA_b','CBA','PEA','YCFAG','BHI','FAA','RM02','GIFU']   # ordered by yield (baseline desc)
MEDIA=M9+RICH

# detection genome x medium (>=2 cows)
det=defaultdict(lambda:defaultdict(int)); allg=set()
for r in csv.DictReader(open(f"{D}/mag_by_medium_detection.tsv"),delimiter='\t'):
    if r['medium'] not in MEDIA: continue
    allg.add(r['genome_id'])
    if r.get('detected','') in ('1','True','TRUE','true'): det[r['genome_id']][r['medium']]+=1
allg=sorted(allg); N=len(allg)
def dd(g,m): return det[g][m]>=2
def anyM9(g): return any(dd(g,m) for m in M9)
def anyRich(g): return any(dd(g,m) for m in RICH)
Km={m:sum(1 for g in allg if dd(g,m)) for m in MEDIA}       # all-genome detections per medium
def enrich(members,m):
    k=sum(1 for g in members if dd(g,m))
    return math.log2(((k+0.5)/(len(members)+1))/((Km[m]+0.5)/(N+1)))

# taxonomy
gfam={}; gphy={}
for r in csv.DictReader(open(f"{RC}/Manuscript/v12/source_data/RumenCEMG_412reps_master.tsv"),delimiter='\t'):
    t=r['gtdb_taxonomy']; fm=re.search(r'f__([^;]*)',t); pm=re.search(r'p__([^;]*)',t)
    gfam[r['genome_id']]=fm.group(1) if fm and fm.group(1) else 'unclassified'
    gphy[r['genome_id']]=pm.group(1) if pm and pm.group(1) else 'unclassified'

# family carriers
famrows=list(csv.DictReader(open(f"{D}/mag_cazy_family_counts.tsv"),delimiter='\t'))
GUILDS=[('cellulose',['GH5','GH8','GH9'],'#0072B2'),
        ('hemicellulose',['GH10','GH26','GH43','GH51','GH53','GH67','GH115','GH120'],'#E69F00'),
        ('pectin',['GH28','PL1','PL9','PL11','CE8','CE12'],'#009E73'),
        ('starch',['GH13','GH15','GH31','GH57','GH77','GH97'],'#D55E00')]
carr=defaultdict(set)
for r in famrows:
    for _,fams,_ in GUILDS:
        for fmly in fams:
            if fmly in r and r.get(fmly,'0') not in ('0','',None): carr[fmly].add(r['genome_id'])
def bh(pvals):
    idx=np.argsort(pvals); q=np.empty(len(pvals)); m=len(pvals); prev=1
    for rank,i in enumerate(idx[::-1]):
        prev=min(prev,pvals[i]*m/(m-rank)); q[i]=prev
    return q
# assemble family rows (n>=20), keep guild blocks
frow=[]; fguild=[]; fcol=[]; fn=[]
for gname,fams,col in GUILDS:
    for fmly in fams:
        if len(carr.get(fmly,set()))>=20:
            frow.append(fmly); fguild.append(gname); fcol.append(col); fn.append(len(carr[fmly]))
A=np.array([[enrich(carr[f],m) for m in MEDIA] for f in frow])
# fisher: carrier vs non-carrier x detected-any-M9
fp=[]
for f in frow:
    cs=carr[f]; nc=[g for g in allg if g not in cs]
    a=sum(anyM9(g) for g in cs); b=len(cs)-a; c=sum(anyM9(g) for g in nc); d=len(nc)-c
    fp.append(fisher_exact([[a,b],[c,d]])[1])
fq=bh(fp)

# taxa (GTDB family, n>=10 fibre-guild genomes)
guildset=set()
for r in csv.DictReader(open(f"{D}/mag_fibre_guilds.tsv"),delimiter='\t'):
    if any(r.get(x,'') in ('1','True','TRUE','true') for x in ('is_cellulolytic','is_hemicellulolytic','is_pectinolytic','is_amylolytic')):
        guildset.add(r['genome_id'])
tf=defaultdict(list)
for g in guildset: tf[gfam[g]].append(g)
tax=[(f,gs) for f,gs in tf.items() if f!='unclassified' and len(gs)>=10]
# order by mean M9 enrichment desc
tax.sort(key=lambda x:-np.mean([enrich(x[1],m) for m in M9]))
B=np.array([[enrich(gs,m) for m in MEDIA] for _,gs in tax])
phycol={'Bacillota':'#8856a7','Bacteroidota':'#2ca25f','Actinomycetota':'#d95f0e','Pseudomonadota':'#3182bd'}
tphy=[gphy[gs[0]] for _,gs in tax]; tn=[len(gs) for _,gs in tax]; tname=[f for f,_ in tax]

# ---------------- figure ----------------
fig=plt.figure(figsize=(7.6,9.4))
gsp=fig.add_gridspec(2,3,width_ratios=[0.05,1.0,0.03],height_ratios=[len(frow),len(tax)],
                     left=0.33,right=0.885,top=0.885,bottom=0.135,wspace=0.015,hspace=0.10)
cmap='RdBu_r'; VMIN,VMAX=-2,2
gcolmap=dict((n,c) for n,_,c in GUILDS)
def gutter(ax,colors,labels,italic=False):
    ax.imshow(np.arange(len(colors)).reshape(-1,1),aspect='auto',
              cmap=matplotlib.colors.ListedColormap(colors),vmin=0,vmax=len(colors)-1)
    ax.set_xticks([]); ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels,fontsize=7,fontstyle=('italic' if italic else 'normal'))
    ax.tick_params(left=False)
    for sp in ax.spines.values(): sp.set_visible(False)

# Panel A
agu=fig.add_subplot(gsp[0,0]); axA=fig.add_subplot(gsp[0,1]); cax=fig.add_subplot(gsp[:,2])
flab=[f'{fr}{"*" if fq[i]<0.05 else ""} (n={fn[i]})' for i,fr in enumerate(frow)]
gutter(agu,fcol,flab)
im=axA.imshow(A,aspect='auto',cmap=cmap,vmin=VMIN,vmax=VMAX)
axA.set_yticks([]); axA.set_xticks(range(len(MEDIA))); axA.tick_params(axis='x',labelbottom=False)
axA.axvline(2.5,color='#111',lw=1.8)
axA.text(-0.30,1.02,'A',transform=axA.transAxes,fontsize=13,fontweight='bold',ha='right',va='bottom')
# guild names in the far-left figure margin (clear of the family labels)
fig.canvas.draw()
posA=axA.get_position()
seen=set()
for i,g in enumerate(fguild):
    if g not in seen:
        seen.add(g); idx=[k for k,x in enumerate(fguild) if x==g]
        yfig=posA.y1-((min(idx)+max(idx)+1)/2)/len(frow)*posA.height
        fig.text(0.045,yfig,g,rotation=90,va='center',ha='center',fontsize=8.5,fontweight='bold',color=gcolmap[g])
# column-group labels (simple, above)
axA.text(1.0,1.04,'defined M9 media',transform=axA.get_xaxis_transform(),ha='center',fontsize=7.5,fontweight='bold',color='#111')
axA.text((len(MEDIA)+2.5)/2,1.04,'rich media (by yield)',transform=axA.get_xaxis_transform(),ha='center',fontsize=7.5,color='#555')

# Panel B
bgu=fig.add_subplot(gsp[1,0]); axB=fig.add_subplot(gsp[1,1],sharex=axA)
tlab=[f'{t} (n={n})' for t,n in zip(tname,tn)]
gutter(bgu,[phycol.get(p,'#999') for p in tphy],tlab,italic=True)
imB=axB.imshow(B,aspect='auto',cmap=cmap,vmin=VMIN,vmax=VMAX)
axB.set_yticks([]); axB.set_xticks(range(len(MEDIA)))
axB.set_xticklabels(MEDIA,rotation=40,ha='right',rotation_mode='anchor',fontsize=7.5)
axB.axvline(2.5,color='#111',lw=1.8)
axB.text(-0.30,1.03,'B',transform=axB.transAxes,fontsize=13,fontweight='bold',ha='right',va='bottom')

# colourbar
cb=fig.colorbar(im,cax=cax); cb.set_label('log2 enrichment vs medium detection rate',fontsize=7.5)
cb.set_ticks([-2,-1,0,1,2]); cb.ax.set_yticklabels(['0.25x','0.5x','1x','2x','4x'],fontsize=7)
from matplotlib.patches import Patch
phys=list(dict.fromkeys(tphy))
fig.legend(handles=[Patch(color=phycol.get(p,'#999'),label=p) for p in phys],loc='lower center',
           ncol=len(phys),fontsize=7,frameon=False,bbox_to_anchor=(0.58,0.02),title='Panel B rows coloured by phylum',title_fontsize=7)
fig.text(0.58,0.06,'* CAZyme family enriched on M9 media (Fisher, BH q<0.05); baseline detection M9 ~21-25%, rich media 8-34%.',
         ha='center',fontsize=6.6,color='#666')
for e in ('png','pdf'): fig.savefig(f"{OUT}/FigS12_media_cazyme_taxa.{e}",bbox_inches='tight')
print("done. families:",len(frow),"taxa:",len(tax))
