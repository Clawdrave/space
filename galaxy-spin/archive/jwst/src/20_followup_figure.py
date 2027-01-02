import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from common import *
J=lambda n: json.load(open(R(n))); INK,MUT,GRID,BL,OR,SURF='#0b0b0b','#52514e','#e1e0d9','#2a78d6','#eb6834','#fcfcfb'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':INK,'figure.facecolor':SURF,'axes.facecolor':SURF}); L=[]
def cnt(n,c,col=BL): f=100*c[0]/sum(c); L.append((n,f,50/sum(c)**.5,f'{f:.1f}%   {c[0]} / {c[1]}',col))
k='all arms together'; a,b=J('followup_mosaic_v2025.json')[k],J('followup_mosaic_v2025gap.json')[k]; cnt('Published list',(158,105),OR); cnt('Public code, 2025 settings: real picture',a['real']); cnt('Public code, 2025 settings: mirrored',a['mirrored']); cnt('Same, one line fixed: real picture',b['real']); cnt('Same, one line fixed: mirrored',b['mirrored'])
fig,ax=plt.subplots(figsize=(8.6,3.9)); y=0; Y=[]
for i,(n,f,e,t,c) in enumerate(L): y-=1+(.45 if i in (1,3) else 0); Y.append(y); ax.errorbar(f,y,xerr=e,fmt='o',ms=8,color=c,lw=2,mec=SURF,mew=1.2); ax.text(65.2,y,t,va='center',fontsize=9,color=MUT,clip_on=False)
ax.axvline(50,color=MUT,lw=1); ax.set_yticks(Y); ax.set_yticklabels([l[0] for l in L]); ax.set_xlim(45,65); ax.set_ylim(Y[-1]-.6,Y[0]+.95); ax.text(50,Y[0]+.6,'no preference',ha='center',fontsize=8.5,color=MUT,bbox=dict(fc=SURF,ec='none',pad=1.5)); ax.text(65.2,Y[0]+.6,'clockwise / counter',fontsize=8.5,color=MUT)
ax.set_xlabel('Share called clockwise (%)'); ax.set_title('A fair program would flip sides in the mirror. This rebuild does not, until one line is fixed.',loc='left',fontsize=11.5,fontweight='bold',pad=10,x=-.47); ax.grid(axis='x',color=GRID,lw=.8); ax.set_axisbelow(True); [ax.spines[s].set_visible(False) for s in ('top','right','left')]; ax.spines['bottom'].set_color(GRID); ax.tick_params(length=0)
fig.text(-.13,-.06,'JADES GOODS-S mosaic, 3,385 objects, about 1,450 of them given a direction. Bars: 1 sigma counting error.',fontsize=8.5,color=MUT); fig.savefig(F('followup_mirror.png'),dpi=150,bbox_inches='tight')
