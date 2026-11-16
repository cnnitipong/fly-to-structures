"""Shared figure style of the manuscript, matching the web model (nitipong.com): ink, pink accent, light grids, Inter."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
INK='#141414'; PINK='#DE5C8E'; PINK_L='#F6D3E1'; MUTED='#6b6b6b'; LIGHT='#c8c8c6'; GRID='#ececea'; MID='#555555'
import os as _os; from matplotlib import font_manager as _fm
for _f in ('Inter-Regular.ttf','Inter-SemiBold.ttf'):   # register the bundled Inter so the figures do not depend on system fonts
    _p=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'fonts',_f)
    if _os.path.exists(_p): _fm.fontManager.addfont(_p)
plt.rcParams.update({'font.family':'Inter','font.size':8.5,'axes.labelsize':8.5,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.5,
    'mathtext.fontset':'dejavusans','axes.edgecolor':'#9a9a98','axes.linewidth':0.7,'axes.labelcolor':INK,'xtick.color':MUTED,'ytick.color':MUTED,
    'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':GRID,'grid.linewidth':0.6,
    'axes.axisbelow':True,'legend.frameon':False,'pdf.fonttype':3,'ps.fonttype':3,'axes.titlesize':8.5,'axes.titleweight':'medium'})
# controller palette (as in the web charts)
STY={'none':dict(c='#9a9a9a',ls=':',m='x',lab='no control'),'self':dict(c=MUTED,ls='--',m='v',lab='self-only'),
     '1hop':dict(c='#444444',ls='-.',m='s',lab='1-hop'),'2hop':dict(c=INK,ls='-',m='o',lab='2-hop'),
     'central':dict(c='#2a2a2a',ls=(0,(6,2)),m='d',lab='centralised'),'2hop_brain':dict(c=PINK,ls='-',m='^',lab='2-hop + brain'),
     'ideal':dict(c=PINK,ls=(0,(2,1.5)),m='',lab='ideal optimiser (LP)')}
BAR={'none':'#ffffff','self':'#d9d9d7','1hop':'#9a9a98','2hop':INK,'central':'#555555','2hop_brain':PINK}
def save(fig,name,P):
    for ext,kw in (('pdf',{}),('png',{'dpi':220})): fig.savefig(P/f'{name}.{ext}',bbox_inches='tight',**kw)
    plt.close(fig)
def label(ax,s,x=-0.02,y=1.02):
    ax.text(x,y,s,transform=ax.transAxes,fontsize=8,fontweight='bold',va='bottom',ha='left',family='DejaVu Sans Mono')
def truss(ax,X,el,r=None,f=None,act=None,removed=None,failed=(),zone=(),supports=None,loads=None,lw0=0.5,dmax=None,fcol=None):
    """Web-style drawing: tension solid, compression dashed, width grows with the stress ratio, pink over the limit,
    open circles on actuated members, heated zone as a pink band, failed members black with a ring, removed member crossed."""
    X=np.asarray(X)[:,:2]
    for e in zone:
        i,j=el[e]; ax.plot(*zip(X[i],X[j]),color=PINK_L,lw=7,solid_capstyle='round',zorder=1)
    for e,(i,j) in enumerate(el):
        if e==removed or e in failed: continue
        rr=0.3 if r is None else r[e]; col=PINK if rr>1.0 else (MID if rr>0.5 else LIGHT); w=lw0+2.0*min(rr,1.6)
        ls=(0,(3,2)) if (f is not None and f[e]<0) else '-'
        ax.plot(*zip(X[i],X[j]),color=col,lw=w,ls=ls,zorder=2,solid_capstyle='butt',dash_capstyle='butt')
    for e in failed:
        i,j=el[e]; c=INK if fcol is None else fcol[e]; ax.plot(*zip(X[i],X[j]),color=c,lw=2.6,zorder=3); m=(X[i]+X[j])/2
        ax.plot(*m,marker='o',ms=3.6,mfc='w',mec=c,mew=1.0,zorder=4)
    if act is not None:
        a=np.abs(act); amax=dmax or max(a.max(),1e-12)
        for e,(i,j) in enumerate(el):
            if e==removed or e in failed or a[e]<0.05*amax: continue
            m=(X[i]+X[j])/2; ax.plot(*m,marker='o',ms=3.4,mfc='w',mec=INK,mew=0.9,zorder=5)
    if removed is not None:
        i,j=el[removed]; m=(X[i]+X[j])/2; ax.plot(*zip(X[i],X[j]),color=INK,lw=0.8,ls=(0,(1,2)),zorder=3); ax.plot(*m,marker='x',ms=7,mew=2.0,color=INK,zorder=6)
    if supports is not None:
        for n in supports:
            x,y=X[n]; ax.add_patch(Polygon([[x-0.06,y],[x-0.32,y+0.16],[x-0.32,y-0.16]],closed=True,fc=INK,ec=INK,zorder=6))
    if loads is not None:
        for n in loads:
            x,y=X[n]; ax.add_patch(Polygon([[x-0.16,y-0.14],[x+0.16,y-0.14],[x,y-0.44]],closed=True,fc=INK,ec=INK,zorder=6))
    ax.set_aspect('equal'); ax.axis('off')
