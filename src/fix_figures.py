"""Clearer method/theory graphics and redrawn panels (v7): method schematic, theory schematics, overview arrows,
single-row procedure, and sparse views of the spatial truss."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle; from mpl_toolkits.mplot3d.art3d import Line3DCollection
from pathlib import Path; from model import Truss, hop_mask
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'font.family':'serif','mathtext.fontset':'dejavuserif'})
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'; R=json.load(open(root/'data/results.json'))
def save(fig,name,extra=()):
    for ext,kw in (('pdf',{}),('png',{'dpi':200})): fig.savefig(P/f'{name}.{ext}',bbox_inches='tight',bbox_extra_artists=list(extra),**kw)
    plt.close(fig)
def box(ax,x,y,w,h,txt,fc='white',fs=8,arts=None,bold=False):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='square,pad=0',fc=fc,ec='k',lw=0.8))
    t=ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,fontweight='bold' if bold else 'normal'); arts.append(t); return t
def arr(ax,p,q,cs='arc3',ls='-'):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=13,lw=0.9,color='k',shrinkA=0,shrinkB=0,connectionstyle=cs,linestyle=ls))
# ===== Method schematic (replaces Fig. 3)
fig=plt.figure(figsize=(6.4,3.3)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,16); ax.set_ylim(0,8.2); ax.axis('off'); A=[]
A.append(ax.text(2.2,7.8,'STRUCTURE',ha='center',fontsize=8,fontweight='bold')); A.append(ax.text(8.0,7.8,'MEMBER k, every step',ha='center',fontsize=8,fontweight='bold')); A.append(ax.text(13.8,7.8,'BRAIN NODE',ha='center',fontsize=8,fontweight='bold'))
box(ax,0.2,2.6,4.0,3.6,'damaged truss\n\n$\\mathbf{f}=\\mathbf{f}_d+\\mathbf{S}\\,\\boldsymbol{\\delta}$\n\n$\\mathbf{S}=\\mathbf{K}_m\\mathbf{B}\\mathbf{K}^{-1}\\mathbf{B}^{T}\\mathbf{K}_m-\\mathbf{K}_m$\n(Eqs. 1, 6)',fc='0.95',arts=A)
ys=[6.3,4.75,3.2,1.65]; txt=['1  read own force $f_k$','2  overload $o_k=\\max(0,\\,r_k-r^{*})$','3  hear $o_j$ from $j\\in\\mathcal{N}_h(k)$','4  update $\\delta_k$, Eq. (4)']
for y,t in zip(ys,txt): box(ax,5.6,y,4.8,1.05,t,arts=A)
for a_,b_ in zip(ys[:-1],ys[1:]): arr(ax,(8.0,a_),(8.0,b_+1.05))
arr(ax,(4.2,5.6),(5.6,6.8)); A.append(ax.text(4.25,6.45,'forces',fontsize=7.5))
arr(ax,(5.6,2.15),(4.2,3.2)); A.append(ax.text(4.3,1.55,'actuate $\\delta_k$',fontsize=7.5))
box(ax,12.0,4.2,3.6,2.0,'worst overload\n$o_{\\max}=\\max_j\\,o_j$',fc='0.95',arts=A)
arr(ax,(10.4,5.27),(12.0,5.6)); A.append(ax.text(10.45,6.6,'ascending $o_k$',fontsize=7.5))
arr(ax,(12.0,4.6),(10.4,3.75)); A.append(ax.text(10.55,3.45,'descending $o_{\\max}$',fontsize=7.5))
A.append(ax.text(13.8,3.3,'weights $e_j=o_j\\,(o_j/o_{\\max})^{p-2}$\nEq. (5); $p=2$: no brain',ha='center',va='top',fontsize=7.5))
A.append(ax.text(8.0,0.85,'self-only: $h=0$;  neighbours: $h=1,2$;  everyone: all $M$ members',ha='center',fontsize=7.5))
A.append(ax.text(2.2,1.6,'best possible: LP, Eq. (7)',ha='center',fontsize=7.5))
save(fig,'figMETH',A)
# ===== Theory schematic (c): influence rings
h=json.load(open(root/'data/sensitivity_vs_hop.json'))['median']
fig=plt.figure(figsize=(3.1,2.6)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(-4.2,4.2); ax.set_ylim(-3.5,3.5); ax.set_aspect('equal'); ax.axis('off'); A=[]
for r_,g_ in [(3.0,'0.95'),(2.1,'0.85'),(1.2,'0.7')]: ax.add_patch(Circle((0,0),r_,fc=g_,ec='k',lw=0.6))
ax.plot([-0.4,0.4],[0,0],'k-',lw=4); A.append(ax.text(0,0.32,'$k$',ha='center',fontsize=9))
for r_,hh,v in [(0.85,1,h[1]),(1.65,2,h[2]),(2.55,3,h[3])]: A.append(ax.text(0,-r_,f'$h={hh}$: {v:.2f}',ha='center',va='center',fontsize=7.5,bbox=dict(fc='white',ec='none',pad=0.3)))
A.append(ax.text(0,3.25,'median influence of actuator $k$ on a member $h$ joints away',ha='center',fontsize=7.5))
save(fig,'figTH_c',A)
# ===== Theory (d): self-only stall, data
c=R['T2']['cases'][1]; T=Truss(tuple(R['T2']['shape']),R['T2']['load_nodes']); Aa=np.array(R['T2']['A']); Ad=Aa.copy(); Ad[33]*=1e-3; act=Ad>1e-2*Aa
fd=T.forces(Ad); S=T.sens(Ad); fa=Ad; dm=5*T.L; m0=hop_mask(T.NB,0); Sm=S*m0; den=((Sm/fa[:,None])**2).sum(0)+1e-12; dl=np.zeros(T.M); H=[]; RR=[]
for t in range(600):
    f=fd+S@dl; r=np.where(act,np.abs(f)/fa,0); ex=np.where(act,np.maximum(0,r-0.95)*np.sign(f)/fa,0); g=(ex[:,None]*Sm).sum(0); dl=np.clip(dl-0.2*g/den,-dm,dm); H.append(dl/dm); RR.append(r)
H=np.array(H); RR=np.array(RR); ov=np.where(RR[-1]>0.95+1e-6)[0]
fig,ax=plt.subplots(figsize=(3.1,2.6)); A=[]; ax2=ax.twinx()
for n_,k in enumerate(ov):
    ls='-' if n_==0 else '--'; ax.plot(np.abs(H[:,k]),color='k',lw=1.4,ls=ls); ax2.plot(RR[:,k],color='0.6',lw=1.2,ls=ls)
ax2.axhline(1,color='0.6',lw=0.6,ls=':'); ax.set_ylim(0,1.15); ax2.set_ylim(0.6,2.0); ax.set_xlim(0,600)
A.append(ax.text(590,1.07,'actuator travel at its limit',fontsize=7.5,ha='right'))
A.append(ax.text(590,0.12,'stress ratio stays above the limit 1.0',fontsize=7.5,ha='right',color='0.35'))
ax.set_xlabel('control step, self-only control'); ax.set_ylabel(r'$|\delta_k|/\delta_{\max,k}$ (black)'); ax2.set_ylabel('stress ratio $r_k$ (grey)',color='0.35')
save(fig,'figTH_d',A)
json.dump({'stall_members':[int(k) for k in ov],'final_ratio':[float(RR[-1,k]) for k in ov],'at_stroke':[bool(abs(H[-1,k])>0.999) for k in ov]},open(root/'data/stall.json','w'))
# ===== Overview (a): arrows to the right members
r2=R['T2']; X=T.nodes; el=T.el; rr=np.abs(fd)/Ad; rr[33]=0; worst=int(np.argmax(rr))
fig=plt.figure(figsize=(6.4,2.6)); ax=fig.add_axes([0,0,1,1]); A=[]
for e,(i,j) in enumerate(el):
    if e==33: continue
    col='0.0' if rr[e]>1 else ('0.5' if rr[e]>0.5 else '0.82'); ax.plot(X[[i,j],0],X[[i,j],1],color=col,lw=0.4+1.8*min(rr[e],1.8),ls='-' if fd[e]>=0 else (0,(3,1.5)))
i,j=el[33]; mx,my=(X[i]+X[j])/2; ax.plot(mx,my,'kx',ms=9,mew=2)
wi,wj=el[worst]; wx,wy=(X[wi]+X[wj])/2
ax.plot(X[r2['load_nodes'],0],X[r2['load_nodes'],1]-0.45,'kv',ms=8); ys=sorted(set(X[X[:,0]==0][:,1])); ax.plot([-0.3]*len(ys),ys,'k>',ms=5); ax.plot([-0.45,-0.45],[-0.2,4.2],'k-',lw=1.5)
ax.add_patch(FancyArrowPatch((3.6,5.3),(mx+0.12,my+0.15),arrowstyle='-|>',mutation_scale=12,lw=0.8,color='k',shrinkA=2,shrinkB=4)); A.append(ax.text(3.7,5.3,'removed member (failed)',fontsize=8,va='center'))
ax.add_patch(FancyArrowPatch((7.4,4.75),(wx+0.15,wy+0.05),arrowstyle='-|>',mutation_scale=12,lw=0.8,color='k',shrinkA=2,shrinkB=3,connectionstyle='arc3,rad=0.25')); A.append(ax.text(7.5,4.75,f'most overloaded neighbour: stress ratio {rr[worst]:.2f}',fontsize=8,va='center'))
A.append(ax.text(3.7,-1.15,'black thick = over the limit (1.0); solid = tension, dashed = compression; width = stress ratio',fontsize=8,va='center'))
A.append(ax.text(12.75,-0.45,'load',fontsize=8,ha='left',va='center')); A.append(ax.text(-0.6,4.6,'support',fontsize=8,ha='left'))
ax.set_xlim(-1,13.6); ax.set_ylim(-1.6,5.7); ax.set_aspect('equal'); ax.axis('off'); save(fig,'figOV_a',A)
# ===== Procedure, single row
fig=plt.figure(figsize=(6.4,1.25)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,24); ax.set_ylim(0,4.4); ax.axis('off'); A=[]
lab=['size members\n80% utilised','remove one\nmember','sensitivities\n$\\mathbf{S}$, Eq. (6)','choose who\nlistens, $h$','local updates\nEqs. (4), (5)','compare with\nLP, Eq. (7)']
w=3.3; gap=0.66
for n_,t in enumerate(lab):
    x=0.15+n_*(w+gap); box(ax,x,0.6,w,3.2,f'{n_+1}\n{t}',arts=A,fs=7.5)
    if n_<5: arr(ax,(x+w,2.2),(x+w+gap,2.2))
save(fig,'fig12',A)
# ===== Spatial truss T3, sparse views
r3=R['T3']; c3=r3['cases'][0]; T3=Truss(tuple(r3['shape']),r3['load_nodes']); A3=np.array(r3['A']); Ad3=A3.copy(); Ad3[c3['removed']]*=1e-3
f3=T3.forces(Ad3); rd=np.abs(f3)/Ad3; rd[c3['removed']]=0; ra=np.array(c3['1hop']['r']); d=np.abs(np.array(c3['1hop']['delta'])); X3=T3.nodes
def frame(ax):
    for a,b in [((0,0,0),(6,0,0)),((0,2,0),(6,2,0)),((0,0,2),(6,0,2)),((0,2,2),(6,2,2)),((6,0,0),(6,2,0)),((6,0,0),(6,0,2)),((6,2,0),(6,2,2)),((6,0,2),(6,2,2))]:
        ax.plot(*zip(a,b),color='0.75',lw=0.6)
    ax.scatter(X3[:,0],X3[:,1],X3[:,2],s=3,c='0.6',depthshade=False)
    ax.plot([0,0,0,0,0],[0,2,2,0,0],[0,0,2,2,0],color='k',lw=2.0)
    ax.set_xlim(0,6);ax.set_ylim(0,2);ax.set_zlim(0,2); ax.set_box_aspect((6,2,2)); ax.view_init(24,-62); ax.set_axis_off()
def rem(ax):
    i,j=T3.el[c3['removed']]; m_=(X3[i]+X3[j])/2; ax.plot(*zip(X3[i],X3[j]),color='k',lw=1,ls=':'); ax.scatter([m_[0]],[m_[1]],[m_[2]],marker='x',s=60,c='k',linewidths=2,depthshade=False)
for name,vals,thr,lbl in [('fig08_a',rd,0.9,'stress ratio'),('fig08_b',ra,0.9,'stress ratio')]:
    fig=plt.figure(figsize=(3.1,2.0)); ax=fig.add_subplot(projection='3d'); frame(ax); sel=np.where(vals>thr)[0]
    segs=[(X3[T3.el[e,0]],X3[T3.el[e,1]]) for e in sel]
    ax.add_collection(Line3DCollection(segs,colors=['k' if vals[e]>1 else '0.45' for e in sel],linewidths=[1.0+2.0*min(vals[e],1.5) for e in sel])); rem(ax)
    fig.subplots_adjust(0,0,1,1); save(fig,name)
fig=plt.figure(figsize=(3.1,2.0)); ax=fig.add_subplot(projection='3d'); frame(ax); sel=np.where(d>0.05*d.max())[0]
ax.add_collection(Line3DCollection([(X3[T3.el[e,0]],X3[T3.el[e,1]]) for e in sel],colors='0.25',linewidths=[0.6+3.0*d[e]/d.max() for e in sel])); rem(ax); fig.subplots_adjust(0,0,1,1); save(fig,'fig03_d')
print('stall',json.load(open(root/'data/stall.json')),'worst',worst,round(rr[worst],3),'T3 over after loss',int((rd>1).sum()),'shown >0.9:',int((rd>0.9).sum()),'after 1hop >0.9:',int((ra>0.9).sum()),'actuated',len(sel))
