"""OpenSees results of the planar systems in the look of an FE post-processor (ANSYS Mechanical style): every element of the
fibre beam-column mesh coloured by the utilisation |N|/N_Rd of its member in nine contour bands, FE nodes, undeformed
wireframe, Max/Min flags, supports, triad and scale bar; one vertical legend with a header block. Vector output.
Rows: systems; columns: no control, self-only, two-hop control.
usage: python3 fe_fig_ansys.py  -> figures/panels/figFE2.pdf/png (rows from ROWS below)"""
import json, numpy as np; from pathlib import Path
import matplotlib as mpl; mpl.rcParams['font.family']='Arial'; mpl.rcParams['pdf.fonttype']=42
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Polygon, Rectangle, FancyBboxPatch
import multihazard as mh
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
BOW=2.5; CHI0=0.9529; SL=3.0                     # bow magnification of buckled members; bay length 3 m
ROWS=[('T1','T1c1',400),('T2','T2c5',500),('F1','F1c6',250)]
import os
if os.environ.get('ONLY'): ROWS=[r for r in ROWS if r[0] in os.environ['ONLY'].split(',')]
COLS=[('none','No control'),('self','Self-only'),('2hop','Two-hop')]
BANDS=['#0000ff','#0055ff','#00aaff','#00ffff','#00ff55','#55ff00','#ffff00','#ffaa00','#ff0000']   # ANSYS default 9 bands
CMAP=ListedColormap(BANDS); NB=len(BANDS); NORM=BoundaryNorm(np.linspace(0,1,NB+1),NB)

def snap(tag):
    p=root/f'data/fe_snap_{tag}.json'
    if not p.exists():   # same case and controller at another fire (T2 without control: 400 C)
        pre,ctrl,_=tag.rsplit('_',2); p=sorted(root.glob(f'data/fe_snap_{pre}_{ctrl}_*.json'))[0]
    D=json.load(open(p)); S=D['snaps']['final']; return D,S
def util_of(D,S):
    A=np.array(D['A']); f=np.array(S['f']); z=set(D['zone']); th=S['temp']
    t=np.array([th if e in z else 20. for e in range(len(f))])
    return np.where(f>=0,np.abs(f)/(A*mh.ky(t)/CHI0),np.abs(f)/(A*mh.kc(t)))

def bay_of(D):
    X=np.array(D['snaps']['final']['X'],float); el=np.array(D['el']); L=np.linalg.norm(X[el[:,1]]-X[el[:,0]],axis=1); return L.min()
TOP=0.36; BOT=0.26; SIDE=0.06           # margins of a viewport (in): header, scale bar and triad, sides
def panel(ax,D,S,head,sc,pw,ph):
    X=np.array(S['X'],float); el=np.array(D['el']); e0=D['e0']; rem=set(S['removed']); u=util_of(D,S); bay=bay_of(D)
    lw=float(np.clip(0.055*bay*sc*72,0.7,1.9)); ms=float(np.clip(0.012*bay*sc*72,0.35,0.9))
    ax.add_collection(LineCollection([X[[i,j]] for i,j in el],colors='#8c8c8c',linewidths=0.3,linestyles=(0,(2,1.5)),zorder=1))
    zp=np.array([X[k] for e in D['zone'] for k in el[e]]); pad=0.12*bay; lo=zp.min(0)-pad; hi=zp.max(0)+pad
    ax.add_patch(Rectangle(lo,*(hi-lo),fc='#ff8c1a',alpha=0.13,ec='#e06a00',lw=0.5,zorder=0.5))
    segs=[]; cols=[]; nodes=[]; alive=[]
    for e,(i,j) in enumerate(el):
        if e==e0 or e in rem: continue
        g=np.array(S['geo'][str(e)],float); c=(g[-1]-g[0])/np.linalg.norm(g[-1]-g[0]); ch=g[0]+np.outer((g-g[0])@c,c); g=ch+BOW*(g-ch)
        for a_,b_ in zip(g[:-1],g[1:]): segs.append([a_,b_]); cols.append(min(u[e],0.9999))
        nodes+=list(g); alive.append(e)
    ax.add_collection(LineCollection(segs,colors=CMAP(NORM(np.array(cols))),linewidths=lw,capstyle='round',zorder=3))
    nodes=np.array(nodes); ax.plot(nodes[:,0],nodes[:,1],'o',ms=ms,mfc='black',mec='none',zorder=4)
    for e in [e0]+list(rem): ax.plot(*X[el[e]].T,color='black',lw=0.9,ls=(0,(1.2,1)),zorder=2)
    fx=X[:,0].min(); fy=X[:,1].min(); frame=D['name']=='F1'
    for n in [n for n in range(len(X)) if (X[n,1]==fy if frame else X[n,0]==fx)]:
        p=X[n]; h=0.045/sc
        tri=[p,p+(-h,-1.6*h),p+(h,-1.6*h)] if frame else [p,p+(-1.6*h,-h),p+(-1.6*h,h)]
        ax.add_patch(Polygon(tri,closed=True,fc='#3c3cff',ec='#00007a',lw=0.3,zorder=5))
    ua=np.array([u[e] for e in alive])
    for e,lab,fc,dy in ((alive[int(ua.argmax())],'Max','#ff0000',1),(alive[int(ua.argmin())],'Min','#0000ff',-1)):
        m=X[el[e]].mean(0); ax.annotate(lab,m,m+np.array([0.16,0.16*dy])/sc,fontsize=4.8,color='white',weight='bold',ha='center',va='center',zorder=7,
                    bbox=dict(boxstyle='square,pad=0.15',fc=fc,ec='black',lw=0.3),arrowprops=dict(arrowstyle='-',lw=0.4,color='black'))
    cx=(X[:,0].min()+X[:,0].max())/2; cy=(X[:,1].min()+X[:,1].max())/2
    hw=pw/2/sc; y0=X[:,1].min()-(BOT)/sc; ax.set_xlim(cx-hw,cx+hw); ax.set_ylim(y0,y0+ph/sc); ax.set_aspect('equal'); ax.axis('off')
    ax.text(0.015,0.985,head,transform=ax.transAxes,fontsize=5.2,va='top',ha='left',color='black',linespacing=1.15,zorder=8)
    tx,ty=cx+hw-0.24/sc,y0+0.035/sc; L=0.085/sc
    ax.annotate('',(tx+L,ty),(tx,ty),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='#d00000',mutation_scale=4)); ax.text(tx+L*1.15,ty,'X',fontsize=4.5,va='center',color='#d00000')
    ax.annotate('',(tx,ty+L),(tx,ty),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='#00a000',mutation_scale=4)); ax.text(tx,ty+L*1.2,'Y',fontsize=4.5,ha='center',va='bottom',color='#00a000')
    bx=cx-hw+0.12/sc; by=y0+0.075/sc
    for k in range(2): ax.add_patch(Rectangle((bx+k*bay,by),bay,0.025/sc,fc='black' if k==0 else 'white',ec='black',lw=0.3,zorder=6))
    for k,t in enumerate(('0','3','6 m')): ax.text(bx+k*bay,by-0.02/sc,t,fontsize=4.3,ha='center',va='top')

def bg(fig,ax):   # ANSYS-like vertical gradient behind each viewport
    ax.imshow(np.linspace(0,1,64)[:,None]*np.array([[[0.74,0.80,0.90]]])+(1-np.linspace(0,1,64)[:,None])*np.array([[[1,1,1]]]),
              extent=[0,1,0,1],transform=ax.transAxes,aspect='auto',zorder=-5,origin='lower')

if __name__=='__main__':
    W=5.4; gap=0.05; lgw=0.62; pw=(W-lgw-2*gap-0.05)/3; CAP=1.95
    geo=[]
    for sys_,pre,th in ROWS:
        D,S=snap(f'{pre}_2hop_{th}'); X=np.array(S['X']); sx,sy=np.ptp(X,axis=0)
        sc=(pw-2*SIDE-0.25)/sx; ph=sy*sc+TOP+BOT
        if ph>CAP: sc=(CAP-TOP-BOT)/sy; ph=CAP
        geo.append((sc,ph))
    H=sum(g[1] for g in geo)+gap*(len(ROWS)-1)+0.02
    fig=plt.figure(figsize=(W,H)); y=H
    for (sys_,pre,th),(sc,ph) in zip(ROWS,geo):
        y-=ph
        for k,(ctrl,lab) in enumerate(COLS):
            D,S=snap(f'{pre}_{ctrl}_{th}'); o=D['out']; t=S['temp']
            state='survived' if not o['collapse'] else (f'collapse in cooling, {t:.0f}\u00b0C' if o['stage']=='cooling' else f'collapse at {t:.0f}\u00b0C')
            head=f"{sys_}  {lab}\n{D['thmax']:.0f}\u00b0C fire{' + cooling' if not o['collapse'] else ''}: {state}\nBuckled: {len(S['buckled'])}"
            ax=fig.add_axes([(k*(pw+gap))/W,y/H,pw/W,ph/H]); bg(fig,ax); panel(ax,D,S,head,sc,pw,ph)
            ax.add_patch(Rectangle((0,0),1,1,transform=ax.transAxes,fill=False,ec='#7f7f7f',lw=0.4,zorder=9))
        y-=gap
    # legend: header block and nine bands with values, Max and Min tags
    lx=(3*(pw+gap)+0.05)/W; lax=fig.add_axes([lx,0.30,lgw/W*0.30,0.50]); top=0.82
    fig.text(lx,top+0.015,'Utilisation\nType: |N|/N$_{Rd}$\nUnit: -\nOpenSees, last\nconverged step',fontsize=5.0,va='bottom',ha='left',linespacing=1.2)
    for b in range(NB): lax.add_patch(Rectangle((0,b),1,1,fc=BANDS[b],ec='black',lw=0.3))
    lax.set_xlim(0,1); lax.set_ylim(0,NB); lax.axis('off')
    for b in range(NB+1): lax.text(1.25,b,f'{b/NB:.3f}'+(' Max' if b==NB else ' Min' if b==0 else ''),fontsize=4.8,va='center',ha='left')
    from matplotlib.lines import Line2D
    kax=fig.add_axes([lx-0.005,0.02,lgw/W,0.25]); kax.axis('off')
    kax.legend(handles=[Line2D([],[],color='black',lw=0.9,ls=(0,(1.2,1)),label='removed\nmember'),
                        Rectangle((0,0),1,1,fc='#ff8c1a',alpha=0.25,ec='#e06a00',lw=0.5,label='heated zone'),
                        Line2D([],[],color='#8c8c8c',lw=0.5,ls=(0,(2,1.5)),label='undeformed'),
                        Line2D([],[],color='black',marker='o',ms=1.5,ls='none',label='FE node'),
                        Line2D([],[],color='none',label='bow of buckled\nmembers x 2.5')],
               loc='lower left',fontsize=4.6,frameon=False,handlelength=1.4,borderaxespad=0,labelspacing=0.6)
    fig.savefig(P/'figFE2.pdf',bbox_inches='tight',pad_inches=0.02); fig.savefig(P/'figFE2.png',dpi=300,bbox_inches='tight',pad_inches=0.02)
    print('saved figFE2',round(W,2),round(H,2))
