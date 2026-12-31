"""Structure drawings: failure cascade and rerouting (figMH_k) and the additional structures (figMH_h).
Members are plain lines on black joints, actuators are short bars on the member, supports stand on hatched ground
and parts that are not discussed stay in light grey."""
import json, numpy as np; from pathlib import Path
from matplotlib.lines import Line2D; from matplotlib.patches import Polygon, Circle, Rectangle
from webstyle import *
from model import Truss, hop_mask; import multihazard as mh, mh_cases as C
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
GREY='#b4b4b2'; ZONE='#e9e9e6'; DASH=(0,(3.2,1.8))

def ground(ax,x0,x1,y,vertical=False,d=0.13,s=0.16):
    """hatched ground line; vertical: a wall to the left of x0 from y=x1[0] to x1[1]"""
    if vertical:
        lo,hi=x1; ax.plot([x0,x0],[lo,hi],color=INK,lw=1.1,zorder=5)
        for v in np.arange(lo,hi+1e-9,s): ax.plot([x0,x0-d],[v,v-d],color=INK,lw=0.6,zorder=5)
    else:
        ax.plot([x0,x1],[y,y],color=INK,lw=1.0,zorder=5)
        for v in np.arange(x0+0.03,x1+1e-9,s): ax.plot([v,v-d],[y,y-d],color=INK,lw=0.6,zorder=5)
def support(ax,x,y,s=0.34,roller=False):
    ax.add_patch(Polygon([[x,y],[x-0.62*s,y-s],[x+0.62*s,y-s]],closed=True,fc='white',ec=INK,lw=0.9,zorder=6)); yb=y-s
    if roller:
        for dx in (-0.36*s,0.36*s): ax.add_patch(Circle((x+dx,yb-0.24*s),0.22*s,fc='white',ec=INK,lw=0.8,zorder=6))
        yb-=0.48*s
    ground(ax,x-1.05*s,x+1.05*s,yb,d=0.36*s,s=0.42*s)
def load(ax,p,q,c=INK,lw=1.2,ms=10): ax.annotate('',xy=q,xytext=p,arrowprops=dict(arrowstyle='-|>',color=c,lw=lw,mutation_scale=ms,shrinkA=0,shrinkB=0),zorder=8)
def bar(ax,p,q,ext,half=0.2,lw=3.6):
    """actuator: filled when it lengthens the member, open when it shortens it"""
    p,q=np.asarray(p),np.asarray(q); u=(q-p)/np.linalg.norm(q-p); m=(p+q)/2 if min(abs(u))<1e-9 else p+0.27*(q-p); a,b=m-half*u,m+half*u
    ax.plot(*zip(a,b),color=PINK,lw=lw,solid_capstyle='butt',zorder=5)
    if not ext: g=0.05*u; ax.plot(*zip(a+g,b-g),color='white',lw=lw-1.7,solid_capstyle='butt',zorder=6)
def joints(ax,X,s=5): ax.scatter(X[:,0],X[:,1],s=s,color=INK,lw=0,zorder=7)

# ---------------- failure cascade and rerouting, T2, member 103, 450 C
def cascade_figure(e0=103,theta=450):
    r2=mh.R['T2']; T=Truss(tuple(r2['shape']),r2['load_nodes']); A=np.array(r2['A']); FS=mh.Fast(T)
    u0=np.abs(FS.solve(A/T.L,np.zeros(T.M))[1]).max(); X=T.nodes; el=T.el; mid=(X[el[:,0]]+X[el[:,1]])/2
    zone=np.where(np.linalg.norm(mid-mid[e0],axis=1)<=1.5)[0]; zone=zone[zone!=e0]
    s0=[]; o0=mh.simulate(T,FS,A,e0,zone,theta,None,2,u0,snaps=s0); s2=[]; o2=mh.simulate(T,FS,A,e0,zone,theta,hop_mask(T.NB,2),2,u0,snaps=s2)
    hot=[q for q in s2 if q['stage']=='fire'][0]; cold=s2[-1]; fT=np.array(o0['fail_T']); assert (fT<=20).all() and o0['collapse'] and not o2['failed']
    fig,axs=plt.subplots(3,1,figsize=(6.8,7.0)); fig.subplots_adjust(left=0,right=1,top=0.965,bottom=0.085,hspace=0.13)
    ymax=X[:,1].max(); W=X[:,0].max(); n_act=[]
    def panel(ax,s,failed=(),act=False,heated=True):
        if heated:
            clip=Rectangle((0,-0.12),W,ymax+0.24,transform=ax.transData); c=Circle(mid[e0],1.5,fc=ZONE,ec='none',zorder=0); ax.add_patch(c); c.set_clip_path(clip)
        for e,(i,j) in enumerate(el):
            if e==e0 or e in failed: continue
            rr=s['r'][e]; ls=DASH if s['f'][e]<0 else '-'
            if rr>1.0:
                ax.plot(*zip(X[i],X[j]),color=INK,lw=3.4,zorder=3,solid_capstyle='butt'); ax.plot(*zip(X[i],X[j]),color='white',lw=1.7,zorder=3,solid_capstyle='butt')
            else: ax.plot(*zip(X[i],X[j]),color=INK if rr>0.5 else GREY,lw=0.5+1.3*rr,ls=ls,zorder=2,solid_capstyle='butt',dash_capstyle='butt')
        for n,e in enumerate(failed):
            i,j=el[e]; ax.plot(*zip(X[i],X[j]),color=INK,lw=3.0,zorder=4,solid_capstyle='butt')
        for n,e in enumerate(failed):
            twin=any(g!=e and np.allclose(mid[g],mid[e]) for g in failed); at=X[el[e,0]]+(0.27 if twin else 0.5)*(X[el[e,1]]-X[el[e,0]])   # crossing diagonals share a midpoint
            ax.text(*at,str(n+1),fontsize=7.2,ha='center',va='center',zorder=9,bbox=dict(boxstyle='circle,pad=0.18',fc='white',ec=INK,lw=0.8))
        if act:
            d=s['dc']; on=[e for e in range(T.M) if e!=e0 and abs(d[e])>=0.05*np.abs(d).max()]; n_act.append(len(on))
            for e in on: bar(ax,X[el[e,0]],X[el[e,1]],d[e]>0)
        i,j=el[e0]; ax.plot(*zip(X[i],X[j]),color=INK,lw=1.0,ls=(0,(1,1.6)),zorder=4); ax.plot(*mid[e0],marker='x',ms=8,mew=2.2,color=INK,zorder=9)
        ax.annotate('103',xy=mid[e0]+[0,-0.08],xytext=mid[e0]+[0.0,-0.5],fontsize=8.5,ha='center',va='center')
        joints(ax,X); ground(ax,0,(-0.12,ymax+0.12),0,vertical=True,d=0.2,s=0.25)
        for n in r2['load_nodes']: load(ax,(X[n,0],X[n,1]-0.06),(X[n,0],X[n,1]-0.72))
        ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-0.35,W+0.25); ax.set_ylim(-0.78,ymax+0.2)
    panel(axs[0],s0[-1],failed=o0['failed']); panel(axs[1],hot,act=True); panel(axs[2],cold,act=True,heated=False)
    t=[f"no control: {len(fT)} members fail in the order shown, collapse at the impact",
       f"two-hop control at {theta} °C: peak ratio {hot['r'].max():.2f}, no failure",
       f"two-hop control after cooling: peak ratio {cold['r'].max():.2f}, residual capacity {o2['lam']/1.25:.2f}"]
    for ax,k,s in zip(axs,'abc',t): ax.set_title(f'({k}) {s}',loc='left',fontsize=9.5,pad=4)
    H=[Line2D([],[],color=INK,lw=1.7,label='tension'),Line2D([],[],color=INK,lw=1.7,ls=DASH,label='compression'),Line2D([],[],color=GREY,lw=0.9,label='stress ratio below 0.5'),
       Line2D([],[],color=INK,lw=3.0,marker='o',mfc='w',mec=INK,ms=7,label='failed member'),
       Line2D([],[],color=PINK,lw=4.2,label='actuator, extended'),Line2D([],[],color='none',marker=[(-2,-.45),(2,-.45),(2,.45),(-2,.45),(-2,-.45)],mfc='w',mec=PINK,mew=1.2,ms=18,label='actuator, retracted'),
       Line2D([],[],color=ZONE,lw=8,label='heated zone'),Line2D([],[],ls='',marker='x',color=INK,ms=7,mew=2,label='removed member')]
    from matplotlib.patheffects import Stroke, Normal
    H.insert(4,Line2D([],[],color='white',lw=1.7,path_effects=[Stroke(linewidth=3.4,foreground=INK),Normal()],label='over the limit'))
    fig.legend(handles=H,loc='lower center',ncol=3,bbox_to_anchor=(0.5,-0.045),fontsize=8.6,handlelength=2.3,columnspacing=1.8,labelspacing=0.45)
    save(fig,'figMH_k',P)
    json.dump(dict(none_failed=len(o0['failed']),none_impact=int(sum(fT<=20)),hop2_peak_fire=float(hot['r'].max()),hop2_peak_cooled=float(cold['r'].max()),hop2_lam=o2['lam']/1.25,
                   hop2_failed=len(o2['failed']),actuated=n_act),open(root/'data/figMH_k.json','w'))
    print('figMH_k',len(fT),hot['r'].max(),cold['r'].max(),o2['lam']/1.25,'actuated',n_act)

# ---------------- additional structures
def structures_figure():
    S={n:json.load(open(root/f'data/mhc_{n}.json')) for n in ['B1','R1','F1']}
    fig=plt.figure(figsize=(6.9,7.5)); gs=fig.add_gridspec(3,2,height_ratios=[0.72,1.75,1.0],width_ratios=[1.35,1],hspace=0.26,wspace=0.06)
    def lines(ax,T,X,f,r):
        for (a,b),ff,rr in zip(T.el,f,r): ax.plot(*zip(X[a],X[b]),color=INK if rr>0.5 else GREY,lw=0.5+1.5*min(rr,1),ls=DASH if ff<0 else '-',zorder=2,solid_capstyle='butt',dash_capstyle='butt')
    def dim(ax,p,q,t,off,rot=0,fs=8.2):
        ax.annotate('',xy=p,xytext=q,arrowprops=dict(arrowstyle='<|-|>',color=INK,lw=0.6,mutation_scale=7,shrinkA=0,shrinkB=0),annotation_clip=False); m=(np.array(p)+q)/2+off; ax.text(*m,t,ha='center',va='center',fontsize=fs,rotation=rot,bbox=dict(fc='white',ec='none',pad=1.2))
    def title(ax,k,t): ax.set_title(f'({k}) {t}',loc='left',fontsize=9,pad=3)
    # bridge
    T=C.STRUCT['B1'](); X=T.nodes; A=np.array(S['B1']['A']); f=T.forces(A); ax=fig.add_subplot(gs[0,:]); lines(ax,T,X,f,np.abs(f)/A); joints(ax,X,7)
    support(ax,0,0); support(ax,12,0,roller=True)
    for k in np.where(np.abs(T.F[1::2])>0)[0]: load(ax,(X[k,0],-0.1),(X[k,0],-0.85),lw=0.9,ms=8)
    dim(ax,(0,2.0),(12,2.0),'12 panels',0); ax.set_xlim(-0.8,12.8); ax.set_ylim(-0.95,2.3); ax.set_aspect('equal'); ax.axis('off'); title(ax,'a','B1, Pratt bridge with crossed diagonals, 61 members')
    # roof, exploded axonometric: top layer, diagonals, bottom layer
    T=C.STRUCT['R1'](); X=T.nodes; top=X[:,2]>0.1; ax=fig.add_subplot(gs[1,0]); a=np.radians(20); b=np.radians(38)
    proj=lambda x,y,z: np.array([x*np.cos(a)-y*np.cos(b)*0.62, x*np.sin(a)*0.62+y*np.sin(b)*0.62+z])
    Q=np.array([proj(*p) for p in X]); c0=[proj(x,y,0) for x,y in ((0,0),(6,0),(6,6),(0,6))]; H=3.3
    kinds=[('top layer',lambda i,j: top[i] and top[j]),('diagonals',lambda i,j: top[i]!=top[j]),('bottom layer',lambda i,j: not top[i] and not top[j])]
    for n,(lab,sel) in enumerate(kinds):
        o=np.array([0,(2-n)*H]); ax.add_patch(Polygon([c+o+[0,.7071] for c in c0],closed=True,fc='none',ec=LIGHT,lw=0.6,zorder=0))
        E=[(i,j) for i,j in T.el if sel(i,j)]
        for i,j in E: ax.plot(*zip(Q[i]+o,Q[j]+o),color=INK,lw=1.1 if n!=1 else 0.55,zorder=2,solid_capstyle='round')
        nd=np.unique(E); ax.scatter(*(Q[nd]+o).T,s=5,color=INK,lw=0,zorder=3)
        e=proj(6,0,.7071)+o; ax.text(e[0]+0.25,e[1]+0.5,f'{lab},\n{len(E)}',fontsize=8,ha='left',va='top',linespacing=1.15)
        if n==0:
            sup=sorted(set(k//3 for k in T.fixed)); ax.scatter(*(Q[sup]+o).T,s=17,marker='^',fc='white',ec=INK,lw=0.8,zorder=5)
            for k in np.where(np.abs(T.F[2::3])>0)[0]: load(ax,Q[k]+o+[0,0.72],Q[k]+o+[0,0.06],lw=0.6,ms=5)
    p,q=proj(0,0,.7071)+[0,-0.0],proj(6,0,.7071); sh=np.array([0.2,-1.0]); dim(ax,tuple(p+sh),tuple(q+sh),'6 bays',0,rot=np.degrees(np.arctan2(*(q-p)[::-1])))
    ax.set_aspect('equal'); ax.axis('off'); ax.autoscale_view(); ax.set_xlim(-3.2,7.6); title(ax,'b','R1, space grid roof, 288 members')
    # frame
    T=C.STRUCT['F1'](); X=T.nodes; A=np.array(S['F1']['A']); f=T.forces(A); ax=fig.add_subplot(gs[1,1]); lines(ax,T,X,f,np.abs(f)/A); joints(ax,X,7)
    for n in sorted(set(k//2 for k in T.fixed)): support(ax,*X[n],s=0.26)
    for k in np.where(np.abs(T.F[1::2])>0)[0]: load(ax,(X[k,0],X[k,1]+0.46),(X[k,0],X[k,1]+0.06),lw=0.7,ms=6)
    for k in np.where(np.abs(T.F[0::2])>0)[0]: load(ax,(X[k,0]-0.7,X[k,1]),(X[k,0]-0.08,X[k,1]),lw=1.3,ms=8)
    dim(ax,(3.6,0),(3.6,6),'6 storeys',0,rot=90); ax.set_xlim(-1.1,4.1); ax.set_ylim(-0.5,6.6); ax.set_aspect('equal'); ax.axis('off'); title(ax,'c','F1, braced frame, 78 members')
    # mean critical temperatures
    ax=fig.add_subplot(gs[2,:]); ks=['none','self','1hop','2hop','central','2hop_brain']; labs=['no control','self-only','one-hop','two-hop','centralised','two-hop + brain']; w=0.14
    for g,n in enumerate(['R1','F1']):
        cs=[c for c in S[n]['cases'] if 'tcr' in c]
        for i,k in enumerate(ks):
            v=np.mean([c['tcr'][k][0] for c in cs]); x=g+(i-2.5)*w; ax.bar(x,v,w*0.86,color=BAR[k],ec=INK,lw=0.6,label=labs[i] if g==0 else None); ax.text(x,v+8,f'{v:.0f}',ha='center',va='bottom',fontsize=7.8,zorder=6,bbox=dict(fc='white',ec='none',pad=0.6))
        ax.plot([g-0.45,g+0.45],[np.mean([c['ideal_tcr'] for c in cs if c.get('ideal_tcr') is not None])]*2,color=INK,ls=(0,(2,1.5)),lw=1.2,label='ideal (LP)' if g==0 else None)
    ax.set_xticks([0,1]); ax.set_xticklabels([f"{n}, {sum('tcr' in c for c in S[n]['cases'])} cases" for n in ['R1','F1']],fontsize=8.4,color=INK); ax.set_ylim(0,520); ax.set_xlim(-0.55,1.55); ax.grid(axis='x',visible=False)
    ax.tick_params(axis='y',labelsize=8); ax.set_ylabel('mean critical\ntemperature (°C)',fontsize=8.4); title(ax,'d','Critical temperature; every B1 case collapses at the impact')
    ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.15),ncol=4,fontsize=8.2,handlelength=1.5,columnspacing=1.4,labelspacing=0.35)
    save(fig,'figMH_h',P)
if __name__=='__main__': cascade_figure(); structures_figure()
