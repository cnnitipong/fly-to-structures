import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import Ellipse, FancyBboxPatch, FancyArrowPatch, Circle; from pathlib import Path
plt.rcParams.update({'font.size':9,'font.family':'serif'}); P=Path(__file__).resolve().parent.parent/'figures/panels'
def arrow(ax,p,q,style='-|>',ls='-',lw=0.9,rad=0.0,sh=3):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle=style,mutation_scale=12,lw=lw,color='k',ls=ls,connectionstyle=f'arc3,rad={rad}',shrinkA=sh,shrinkB=sh))
# (a) fly hierarchy
fig=plt.figure(figsize=(3.3,3.4)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,10); ax.set_ylim(0,10.5); ax.axis('off'); A=[]
ax.add_patch(Ellipse((5,9.3),5.8,1.7,fc='0.9',ec='k',lw=0.8)); A.append(ax.text(5,9.3,'brain: $\\sim$139,000 neurons,\nsparse wiring',ha='center',va='center',fontsize=8))
ax.add_patch(FancyBboxPatch((1.1,2.25),7.8,5.15,boxstyle='round,pad=0.1',fc='white',ec='k',lw=0.8)); A.append(ax.text(5,7.0,'ventral nerve cord: six leg circuits',ha='center',va='center',fontsize=8,style='italic'))
arrow(ax,(4.4,8.5),(4.4,7.5)); arrow(ax,(5.6,7.5),(5.6,8.5),ls=':')
A.append(ax.text(3.1,8.0,'descending\ncommands',ha='right',va='center',fontsize=7)); A.append(ax.text(6.9,8.0,'ascending\nfeedback',ha='left',va='center',fontsize=7))
legs={'LF':(3.2,6.15),'LM':(3.2,5.0),'LH':(3.2,3.85),'RF':(6.8,6.15),'RM':(6.8,5.0),'RH':(6.8,3.85)}
for k,(x,y) in legs.items(): ax.add_patch(Circle((x,y),0.38,fc='0.85',ec='k',lw=0.8)); A.append(ax.text(x,y,k,ha='center',va='center',fontsize=7))
def sar(p,q): ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=9,lw=0.8,color='k',shrinkA=0,shrinkB=0))
for col,sx in [('L',-1),('R',1)]:
    for a_,b_ in [('M','F'),('H','M')]:
        (x,y1),(_,y2)=legs[col+a_],legs[col+b_]
        sar((x+sx*0.2,y1+0.36),(x+sx*0.2,y2-0.36)); A.append(ax.text(x+sx*0.42,(y1+y2)/2,'1, 2',ha='left' if sx>0 else 'right',va='center',fontsize=6.5))
        sar((x-sx*0.2,y2-0.36),(x-sx*0.2,y1+0.36)); A.append(ax.text(x-sx*0.36,(y1+y2)/2,'3',ha='right' if sx>0 else 'left',va='center',fontsize=6.5))
for p in ['F','M','H']:
    (x1,y),(x2,_)=legs['L'+p],legs['R'+p]; sar((x1+0.42,y+0.1),(x2-0.42,y+0.1)); sar((x2-0.42,y-0.1),(x1+0.42,y-0.1)); A.append(ax.text(5,y+0.27,'2, 3',ha='center',va='center',fontsize=6.5))
A.append(ax.text(1.35,2.95,'1  swinging leg inhibits swing of front leg\n2  leg entering stance excites front and opposite leg\n3  leg late in stance excites rear and opposite leg',ha='left',va='center',fontsize=6.5,linespacing=1.25))
A.append(ax.text(5,0.95,'legs: 42 actuated joints,\nproprioceptive and contact sensors',ha='center',va='center',fontsize=8))
arrow(ax,(5,2.15),(5,1.55),lw=0.9,sh=0)
fig.savefig(P/'fig00_a.pdf',bbox_inches='tight',bbox_extra_artists=A); fig.savefig(P/'fig00_a.png',dpi=200,bbox_inches='tight',bbox_extra_artists=A); plt.close(fig)
# (b) structural hierarchy
fig=plt.figure(figsize=(3.3,3.4)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,10); ax.set_ylim(0,10.5); ax.axis('off'); A=[]
ax.add_patch(FancyBboxPatch((2.7,8.6),4.6,1.4,boxstyle='round,pad=0.1',fc='0.9',ec='k',lw=0.8)); A.append(ax.text(5,9.3,'designer\nallowable stress $\\sigma_a$',ha='center',va='center',fontsize=8))
ax.add_patch(FancyBboxPatch((1.1,2.6),7.8,4.8,boxstyle='round,pad=0.1',fc='white',ec='k',lw=0.8)); A.append(ax.text(5,7.0,'member network',ha='center',va='center',fontsize=8,style='italic'))
arrow(ax,(4.4,8.5),(4.4,7.5)); A.append(ax.text(3.1,8.0,'set once,\nno model',ha='right',va='center',fontsize=7))
# small truss: 6 members around two joints
pts={'a':(2.9,5.0),'b':(4.3,6.2),'c':(5.7,6.2),'d':(7.1,5.0),'e':(4.3,3.9),'f':(5.7,3.9)}
mem=[('a','b'),('b','c'),('c','d'),('a','e'),('e','f'),('f','d'),('b','e'),('c','f'),('b','f')]
for i,(p,q) in enumerate(mem):
    (x1,y1),(x2,y2)=pts[p],pts[q]; ax.plot([x1,x2],[y1,y2],color='k',lw=2.2 if i==8 else 1.2,ls=(0,(2,1.5)) if i==8 else '-')
    ax.add_patch(Circle(((x1+x2)/2,(y1+y2)/2),0.2,fc='white',ec='k',lw=0.7))
A.append(ax.text(5,5.5,'$k$',ha='center',va='center',fontsize=7))
A.append(ax.text(5,3.0,'each member: force sensor, length actuator,\nhears signed overload of joint-sharing members',ha='center',va='center',fontsize=7))
A.append(ax.text(5,1.1,'structure: forces $\\mathbf{f}=\\mathbf{f}_d+\\mathbf{S}\\boldsymbol{\\delta}$\nreturned to the sensors',ha='center',va='center',fontsize=8))
arrow(ax,(4.6,2.5),(4.6,1.8),lw=0.9,sh=0); arrow(ax,(5.4,1.8),(5.4,2.5),ls=':',lw=0.9,sh=0)
fig.savefig(P/'fig00_b.pdf',bbox_inches='tight',bbox_extra_artists=A); fig.savefig(P/'fig00_b.png',dpi=200,bbox_inches='tight',bbox_extra_artists=A); plt.close(fig)
