"""Deformed shapes from the OpenSees model (figFE2). Each panel: the actual member chains of the FE model, displacements
magnified, members drawn by stress ratio, buckled members pink, members removed after rupture or snap-through dotted.
usage: python3 fe_fig2.py TAG1:snapkey:title TAG2:snapkey:title ..."""
import sys, json, numpy as np
from webstyle import *
from pathlib import Path
from matplotlib.lines import Line2D
import multihazard as mh
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
specs=[a.split(':',2) for a in sys.argv[1:]]
AMP=float(__import__('os').environ.get('AMP','1')); BOW=float(__import__('os').environ.get('BOW','5'))
fig,axs=plt.subplots(len(specs),1,figsize=(6.9,1.95*len(specs)))
axs=np.atleast_1d(axs)
for ax,(tag,key,title) in zip(axs,specs):
    D=json.load(open(root/f'data/fe_snap_{tag}.json')); S=D['snaps'][key]; X=np.array(S['X']); el=np.array(D['el']); A=np.array(D['A'])
    X0=X/X[:, :2].max()*0+X   # joint coordinates in m
    zone=set(D['zone']); th=S['temp']; f=np.array(S['f'])
    temp=np.array([th if e in zone else 20. for e in range(len(el))])
    fa=np.where(f>=0,A*mh.ky(temp)/0.9529,A*mh.kc(temp))
    r=np.abs(f)/fa
    for e in zone:
        i,j=el[e]; ax.plot(*zip(X[i][:2],X[j][:2]),color=PINK_L,lw=6,solid_capstyle='round',zorder=1)
    buck=set(S['buckled']); rem=set(S['removed'])
    for e,(i,j) in enumerate(el):
        if e==D['e0']:
            m=(X[i]+X[j])/2; ax.plot(*zip(X[i][:2],X[j][:2]),color=INK,lw=0.7,ls=(0,(1,2)),zorder=3); ax.plot(*m[:2],marker='x',ms=6,mew=1.8,color=INK,zorder=6); continue
        if e in rem:
            ax.plot(*zip(X[i][:2],X[j][:2]),color=MUTED,lw=0.9,ls=(0,(1,1.5)),zorder=2); continue
        g=np.array(S['geo'][str(e)])[:,:2]; n=len(g); s_=np.linspace(0,1,n)
        straight=np.outer(1-s_,X[i][:2])+np.outer(s_,X[j][:2])
        # magnified: joint displacement interpolated + local deviation from the chord
        ga=g[0]+np.outer(s_,g[-1]-g[0]); dev=g-ga
        pa=X[i][:2]+AMP*(g[0]-X[i][:2]); pb=X[j][:2]+AMP*(g[-1]-X[j][:2])
        poly=np.outer(1-s_,pa)+np.outer(s_,pb)+BOW*dev
        if e in buck: col=PINK; w=2.2
        else:
            rr=r[e]; col=MID if rr>0.5 else LIGHT; w=0.5+1.6*min(rr,1.2)
        ls=(0,(3,2)) if (f[e]<0 and e not in buck) else '-'
        ax.plot(poly[:,0],poly[:,1],color=col,lw=w,ls=ls,zorder=4 if e in buck else 2,solid_capstyle='round',dash_capstyle='butt')
    sup=[n for n in range(len(X)) if X[n][0]==X[:,0].min()]
    ax.plot(X[sup,0]-0.25,X[sup,1],'s',color=INK,ms=3.5)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title,loc='left',fontsize=8)
h=[Line2D([],[],color=MID,lw=1.6,label='tension'),Line2D([],[],color=MID,lw=1.6,ls=(0,(3,2)),label='compression'),Line2D([],[],color=PINK,lw=2.2,label='buckled (OpenSees)'),
   Line2D([],[],color=MUTED,lw=0.9,ls=(0,(1,1.5)),label='removed (rupture or snap-through)'),Line2D([],[],color=PINK_L,lw=6,label='heated zone'),
   Line2D([],[],ls='',marker='x',color=INK,ms=6,mew=1.8,label='member lost at impact')]
axs[-1].legend(handles=h,loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=6,fontsize=6.5,handlelength=1.8,columnspacing=1.0)
fig.text(0.99,0.005,f'joint displacements to scale, member bow magnified {BOW:g}x',ha='right',fontsize=6.5,color=MUTED)
save(fig,'figFE2',P)
