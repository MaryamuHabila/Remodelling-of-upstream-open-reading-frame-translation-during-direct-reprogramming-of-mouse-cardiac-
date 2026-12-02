#!/usr/bin/env python3
"""Draw Fig 7 (summary model and experimental tests). Values are taken from Fig 5 and Fig 6.
Usage: python3 make_fig7_model.py Fig7
Requires: matplotlib (Liberation Sans or Arial font)."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, Rectangle
plt.rcParams.update({'font.family':'Liberation Sans','mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic'})
B='#0072B2'; O='#D55E00'; G='#009E73'; GR='#999999'
fig=plt.figure(figsize=(10,8.2),dpi=300); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,100); ax.set_ylim(0,82); ax.axis('off')
def mrna(y,x0=12,lead=20,cds=40,label=None,uorfs=((3,6.2,O,0.45),(5.4,12,B,-0.45))):
    ax.plot([x0,x0+lead+cds+6],[y,y],color='#444',lw=1.6,zorder=1)
    ax.add_patch(Ellipse((x0,y),1.6,2.2,color='#444',zorder=2))
    for a,b,c,dy in uorfs: ax.add_patch(Rectangle((x0+a,y-0.45+dy),b-a,0.9 if dy else 1.8,color=c,zorder=2))
    ax.add_patch(Rectangle((x0+lead,y-1.3),cds,2.6,color='#d9d9d9',ec='#777',zorder=2))
    ax.text(x0+lead+cds/2,y,'CDS',ha='center',va='center',fontsize=9,color='#333',zorder=3)
    return x0,lead,cds
def ribo(x,y,c='#6b4c9a'):
    ax.add_patch(Ellipse((x,y+1.9),2.4,1.7,color=c,alpha=0.85,zorder=4)); ax.add_patch(Ellipse((x,y+3.1),1.7,1.2,color=c,alpha=0.85,zorder=4))
def panel(l,x,y): ax.text(x,y,l,fontsize=15,fontweight='bold',va='top')
# panel a: Jph2
panel('a',1,81); ax.text(6,80.3,'Jph2 (junctophilin-2): uORF engagement rises as translational efficiency falls',fontsize=11,va='top',style='italic')
for y,lab,nu,nc,txt in [(70,'Day 0',1,5,'leader share 12.9%\nuORF/CDS 0.015 (GUG), 0.035 (AUG)'),(58,'Day 5',4,6,'leader share 18.9%\nuORF/CDS 0.053 (GUG), 0.093 (AUG)')]:
    ax.text(2,y,lab,fontsize=10,va='center',fontweight='bold')
    x0,lead,cds=mrna(y)
    for i in range(nu): ribo(x0+3.6+i*2.6,y)
    for i in range(nc): ribo(x0+lead+4+i*6.4,y)
    ax.text(x0+lead+cds+8,y+0.5,txt,fontsize=8.2,va='center')
ax.text(12,50.6,'GUG uORF (213–245, upper)',color=O,fontsize=8); ax.text(32,50.6,'AUG uORF (236–331, lower)',color=B,fontsize=8)
ax.text(52,50.6,'mRNA ↑ (log2 +0.69)   TE ↓ (log2 −1.27)',fontsize=8.5)
# panel b: Atp2a2
panel('b',1,46); ax.text(6,45.3,'Atp2a2 (SERCA2a): uORF occupancy scales with an amplified CDS',fontsize=11,va='top',style='italic')
for y,lab,nu,nc in [(37,'Day 0',1,1),(27,'Day 5',3,8)]:
    ax.text(2,y,lab,fontsize=10,va='center',fontweight='bold')
    x0,lead,cds=mrna(y,uorfs=((6,15,O,0),))
    for i in range(nu): ribo(x0+7+i*3.2,y)
    for i in range(nc): ribo(x0+lead+3+i*4.8,y)
ax.text(80,37.5,'uORF/CDS 0.036',fontsize=8.2,va='center'); ax.text(80,27.5,'uORF/CDS 0.031\nTE ↑ (log2 +1.33)',fontsize=8.2,va='center')
# panel c: roadmap
panel('c',1,19.5); ax.text(6,18.8,'Experimental tests',fontsize=11,va='top')
boxes=[('5′ leader reporters','$\\it{Jph2}$, $\\it{Loxl1}$, $\\it{Atp2a2}$ leaders\nin fibroblasts and day 5 cells'),
('uORF start-codon mutants','Mutation should raise $\\it{Jph2}$\nreporter output, most at day 5'),
('Protein versus mRNA','Junctophilin-2, SMARCD3, HAND2;\nwith and without YBX1 depletion'),
('Function in iCMs','uORF-free $\\it{Jph2}$ during reprogramming:\nT-tubules, dyads, Ca$^{2+}$ transients')]
for i,(h,t) in enumerate(boxes):
    x=2+i*24.5
    ax.add_patch(FancyBboxPatch((x,2),22.5,13,boxstyle='round,pad=0.4,rounding_size=1.2',fc='#f2f2f2',ec='#888'))
    ax.text(x+11.25,12.6,h,ha='center',fontsize=9.5,fontweight='bold'); ax.text(x+11.25,6.8,t,ha='center',va='center',fontsize=8.3)
    if i<3: ax.annotate('',xy=(x+24.6,8.5),xytext=(x+23.3,8.5),arrowprops=dict(arrowstyle='->',color='#555'))
ax.add_patch(Ellipse((86,77.5),2.4,1.7,color='#6b4c9a',alpha=0.85)); ax.add_patch(Ellipse((86,78.7),1.7,1.2,color='#6b4c9a',alpha=0.85)); ax.text(88.5,78,'ribosome',fontsize=8,va='center')
import sys
out = sys.argv[1] if len(sys.argv) > 1 else 'Fig7'
fig.savefig(out + '.png', dpi=300)
