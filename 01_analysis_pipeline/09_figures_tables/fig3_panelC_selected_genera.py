import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from PIL import Image
import numpy as np
plt.rcParams['font.family']='Liberation Sans'
SRC='/mnt/user-data/uploads/2026/Rumen_CEMG/Manuscript/Final_draft/v3_tracked/Figures/Fig3.tiff'
im=Image.open(SRC).convert('RGB'); W,H=im.size
# find left edge of panel C: Code layout widths 1,1,0.95 -> C starts ~ 2/2.95 of width
cut=1880
ab=im.crop((0,0,cut,H))
dpi=300; wC=(W-cut)/dpi; hC=H/dpi
fig=plt.figure(figsize=(wC,hC),dpi=dpi)
ax=fig.add_axes([0.20,0.224,0.76,0.579])
G='#1B9E77'; O='#D95F02'
labels=['Richness-optimal\n(CBA + M9-inulin +\nRM02)','Rumen-optimal\n(CBA + M9-cellulose)']
tot=[78.42,53.08]; tsd=[6.17,7.63]
sel=[86.7,88.3]; ssd=[4.7,5.3]
x=np.arange(2); w=0.375
for xs,vals,sds,col in ((x-w/2,tot,tsd,G),(x+w/2,sel,ssd,O)):
    ax.bar(xs,vals,width=w*0.98,color=col,alpha=0.7,linewidth=0)
    ax.errorbar(xs,vals,yerr=sds,fmt='none',ecolor='black',elinewidth=0.9,capsize=3,capthick=0.9)
    for xi,v,s in zip(xs,vals,sds): ax.text(xi,v+s+2,f'{v:.0f}',ha='center',va='bottom',fontsize=7.4)
ax.set_ylim(0,104); ax.set_yticks([0,25,50,75,100]); ax.set_xticks(x); ax.set_xticklabels(labels,fontsize=5.6)
ax.set_xlim(-0.6,1.6)
ax.tick_params(axis='y',labelsize=7.2,width=0.8,length=2.5); ax.tick_params(axis='x',width=0.8,length=2.5)
ax.set_ylabel('Genus richness (%)',fontsize=8,fontweight='bold')
for s in ax.spines.values(): s.set_linewidth(1.0)
from matplotlib.patches import Patch
fig.legend(handles=[Patch(facecolor=G,alpha=0.7,linewidth=0,label='Total genus richness (%)'),Patch(facecolor=O,alpha=0.7,linewidth=0,label='Selected rumen genera in RF (%)')],
           loc='upper left',bbox_to_anchor=(0.20,0.965),frameon=False,fontsize=7.2,handlelength=1.6,handleheight=1.1,labelspacing=0.35)
fig.text(0.02,0.955,'C)',fontsize=16,va='top')
fig.savefig('panelC.png',dpi=dpi)
c=Image.open('panelC.png').convert('RGB')
assert c.size[1]==H, c.size
out=Image.new('RGB',(W,H),'white'); out.paste(ab,(0,0)); out.paste(c,(cut,0))
out.save('Fig3.tiff',compression='tiff_lzw',dpi=(300,300)); out.save('Fig3.png',dpi=(300,300)); out.save('Fig3.pdf',resolution=300)
print(out.size)
