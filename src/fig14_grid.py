"""Fig. 14 as a grid of plan views: rows = state (after loss, after one-hop control, actuation), columns = layers z = 2, 1, 0."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection; from matplotlib import cm, colors
from pathlib import Path; from model import Truss
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'font.family':'serif','mathtext.fontset':'dejavuserif'})
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'; R=json.load(open(root/'data/results.json'))
r3=R['T3']; c=r3['cases'][0]; T=Truss(tuple(r3['shape']),r3['load_nodes']); X=T.nodes; el=T.el; e0=c['removed']
A=np.array(r3['A']); Ad=A.copy(); Ad[e0]*=1e-3; f=T.forces(Ad); rd=np.abs(f)/Ad; rd[e0]=0
ra=np.array(c['1hop']['r']); d=np.abs(np.array(c['1hop']['delta'])); dn=d/d.max()
rows=[('after the loss',rd,'s'),('after one-hop control',ra,'s'),('one-hop actuation',dn,'a')]
cs=colors.Normalize(0.5,1.2); ca=colors.Normalize(0,1); cmap=plt.get_cmap('Greys')
fig,axs=plt.subplots(3,3,figsize=(6.7,3.5)); plt.subplots_adjust(left=0.08,right=0.86,top=0.88,bottom=0.11,wspace=0.08,hspace=0.55)
zmax=X[:,2].max(); layers=[zmax,1,0]; names=['top layer, z = 2','middle layer, z = 1','bottom layer, z = 0']
for ri,(rl,v,kind) in enumerate(rows):
    norm,thr=(cs,0.9) if kind=='s' else (ca,0.05)
    for ci,z in enumerate(layers):
        ax=axs[ri,ci]; ax.set_xlim(-0.4,6.4); ax.set_ylim(-0.4,2.4); ax.set_aspect('equal')
        ax.set_xticks(range(7)); ax.set_yticks(range(3)); ax.grid(color='0.88',lw=0.5); ax.tick_params(length=2,labelsize=7)
        if ri<2: ax.set_xticklabels([])
        if ci>0: ax.set_yticklabels([])
        for s in ax.spines.values(): s.set_linewidth(0.8)
        ax.axvspan(-0.4,0,color='0.80',lw=0)                      # supports at x = 0
        bg=[];hi=[];hv=[];hl=[];vert=[]
        for e,(i,j) in enumerate(el):
            zi,zj=X[i,2],X[j,2]
            if min(zi,zj)!=z: continue                            # draw each member in the panel of its lower end
            p,q=X[i,:2],X[j,:2]; inlayer=zi==zj
            if np.allclose(p,q):                                  # vertical member: a ring at the node
                if v[e]>thr: vert.append((p,v[e]))
                continue
            if inlayer: bg.append((p,q))
            if v[e]>thr and e!=e0: hi.append((p,q)); hv.append(v[e]); hl.append('-' if inlayer else (0,(2,1.5)))
        ax.add_collection(LineCollection(bg,colors='0.82',linewidths=0.5))
        o=np.argsort(hv)
        for k in o: ax.plot(*zip(*hi[k]),color=cmap(norm(hv[k])*0.8+0.2),lw=1.0+2.2*norm(hv[k]),ls=hl[k],solid_capstyle='butt')
        for p,val in vert: ax.scatter(*p,s=40,facecolors='none',edgecolors=[cmap(norm(val)*0.8+0.2)],linewidths=1.5,zorder=4)
        nz=X[X[:,2]==z]; ax.scatter(nz[:,0],nz[:,1],s=4,c='0.45',zorder=3)
        i,j=el[e0]
        if min(X[i,2],X[j,2])==z:
            ax.plot(*zip(X[i,:2],X[j,:2]),color='k',lw=0.8,ls=':'); m=(X[i,:2]+X[j,:2])/2; ax.scatter(*m,marker='x',s=45,c='k',linewidths=1.8,zorder=5)
        ln=[n for n in r3['load_nodes'] if X[n,2]==z]
        ax.scatter(X[ln,0],X[ln,1],marker='s',s=22,c='k',zorder=5) if ln else None
        if ri==0: ax.set_title(names[ci],fontsize=8.5,pad=16)
    axs[ri,0].set_ylabel('y',fontsize=8); fig.text(0.08,axs[ri,0].get_position().y1+0.012,f'({"abc"[ri]}) {rl}',fontsize=8.5,fontweight='bold',va='bottom')
for ax in axs[2]: ax.set_xlabel('x (bay)',fontsize=8)
for ri,(norm,lab) in enumerate([(cs,'stress ratio $r$'),(cs,'stress ratio $r$'),(ca,r'$|\delta_k|/\max|\delta|$')]):
    pos=axs[ri,2].get_position(); cax=fig.add_axes([0.875,pos.y0,0.015,pos.height])
    sm=cm.ScalarMappable(norm=colors.Normalize(norm.vmin,norm.vmax),cmap=colors.ListedColormap(cmap(np.linspace(0.2,1.0,256)))); cb=fig.colorbar(sm,cax=cax); cb.set_label(lab,fontsize=7.5); cb.ax.tick_params(labelsize=7)
for ext,kw in (('pdf',{}),('png',{'dpi':220})): fig.savefig(P/f'fig14_grid.{ext}',**kw)
print('drawn ok; vertical highlighted:',[ (rl,int(sum(1 for e,(i,j) in enumerate(el) if np.allclose(X[i,:2],X[j,:2]) and v[e]>(0.9 if k=='s' else 0.05)))) for rl,v,k in rows])
