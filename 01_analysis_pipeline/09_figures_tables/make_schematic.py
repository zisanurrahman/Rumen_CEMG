import os  # added: paths come from environment variables set by config.sh
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
OUT=os.path.expandvars("${ANALYSIS_DIR}/Manuscript/coauthor_revision_2026-08/figures")
CEM='#1b9e4b'; RFc='#d1620a'; BL='#4e79a7'; GY='#6b6b6b'
fig,ax=plt.subplots(figsize=(13,6.2)); ax.set_xlim(0,13); ax.set_ylim(0,6.2); ax.axis('off')
plt.rcParams.update({'font.family':'DejaVu Sans'})
def box(x,y,w,h,text,fc,tc='white',fs=9.5):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.04,rounding_size=0.12",fc=fc,ec='none'))
    ax.text(x+w/2,y+h/2,text,ha='center',va='center',color=tc,fontsize=fs,fontweight='bold')
def arrow(x1,y1,x2,y2,c=GY):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=16,color=c,lw=1.8))
ax.text(6.5,5.95,'Figure 1. Experimental design',ha='center',fontsize=13,fontweight='bold')
box(0.3,3.9,2.0,1.1,'9 dairy cows\nrumen digesta',GY,fs=10)
box(3.2,4.6,3.4,1.0,'Culture enrichment (CEMG)\n10 anaerobic media, per cow',CEM,fs=9.5)
box(3.2,2.9,3.4,1.0,'Direct sequencing (RF)\npaired digesta, host-depleted',RFc,fs=9.5)
arrow(2.3,4.6,3.2,5.1,CEM); arrow(2.3,4.3,3.2,3.4,RFc)
box(7.2,4.6,2.4,1.0,'98 culture-plate\nshotgun libraries',CEM,fs=9)
box(7.2,2.9,2.4,1.0,'9 direct-digesta\nshotgun libraries',RFc,fs=9)
arrow(6.6,5.1,7.2,5.1,CEM); arrow(6.6,3.4,7.2,3.4,RFc)
box(10.1,3.75,2.6,1.6,'Per-cow co-assembly\n+ binning + dRep\n(same pipeline both arms)',BL,fs=9)
arrow(9.6,5.1,10.1,4.9,CEM); arrow(9.6,3.4,10.1,4.3,RFc)
box(0.4,1.2,3.0,1.2,'412-genome catalogue\n(366 CEMG + 46 RF)\n58-79.5% novel',BL,fs=8.8)
box(3.8,1.2,2.9,1.2,'Read-based recovery\n+ minimal media panel',GY,fs=9)
box(7.1,1.2,2.6,1.2,'Genome-resolved\nfunction (fibre/VFA/H2)\n+ in-silico FBA',GY,fs=8.8)
box(10.0,1.2,2.7,1.2,'Host-linked virome\n413 direct virus-host\nlinks',GY,fs=8.8)
arrow(11.4,3.75,11.3,2.4,BL)
arrow(11.0,3.9,8.4,2.4,BL); arrow(10.6,3.9,5.2,2.45,BL); arrow(10.3,3.9,1.9,2.45,BL)
ax.text(6.5,0.5,'Culture enrichment and direct sequencing are compared through one identical assembly and binning pipeline.',
        ha='center',fontsize=9,style='italic',color='#444')
for e in ('png','pdf'): fig.savefig(f"{OUT}/Fig1_design_schematic.{e}",bbox_inches='tight',dpi=200)
print("schematic done (98 libraries)")
