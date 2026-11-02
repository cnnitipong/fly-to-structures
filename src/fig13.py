import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from pathlib import Path
from model import Truss, hop_mask; from minimax import ctrl, R, root
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'font.family':'serif'}); P=root/'figures/panels'
D=json.load(open(root/'data/minimax2.json')); sel=[('T1',1),('T1',14),('T1',27),('T2',16),('T2',33),('T2',50)]
rows=[r for n in D for r in D[n] if (n,r['removed']) in sel]
fig,ax=plt.subplots(figsize=(3.1,2.6)); x=np.arange(3); w=0.26; H={2:'',8:'//',16:'xx'}; S={}
for i,p in enumerate((2,8,16)):
    v=[np.mean([r[f'{mk}_p{p}_s600'][0]-r['lp'] for r in rows]) for mk in ['1hop','2hop','central']]; S[p]=v
    ax.bar(x+(i-1)*w,v,w,color='white',edgecolor='k',hatch=H[p],lw=0.6,label=f'p = {p}')
ax.set_xticks(x,['1-hop','2-hop','centralised']); ax.set_ylabel('mean final ratio minus LP optimum'); ax.set_ylim(0,0.36); ax.axhline(0,color='k',lw=0.6)
lg=ax.legend(frameon=False,loc='upper right'); fig.savefig(P/'fig13_a.pdf',bbox_inches='tight',bbox_extra_artists=[lg]); fig.savefig(P/'fig13_a.png',dpi=200,bbox_inches='tight',bbox_extra_artists=[lg]); plt.close(fig)
r=R['T2']; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); dm=5.0*T.L; c=[c for c in r['cases'] if c['removed']==16][0]
Ad=A.copy(); Ad[16]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); Sm=T.sens(Ad); m1=hop_mask(T.NB,1); m2=hop_mask(T.NB,2)
runs=[('1-hop, p = 2',m1,2,'0.6',(0,(4,2))),('2-hop, p = 2',m2,2,'0.3','-.'),('1-hop + broadcast, p = 16',m1,16,'0.45','-'),('2-hop + broadcast, p = 16',m2,16,'0.0','-')]
fig,ax=plt.subplots(figsize=(3.1,2.6)); res={}
for lab,m,p,col,ls in runs:
    o=ctrl(fd,Sm,Ad,act,m,dm,p=p,ref='global',steps=600,); h=np.array(o['hist']); res[lab]=o['final']
    ax.plot(np.arange(len(h))*10,h,color=col,ls=ls,lw=1.6 if p==16 else 1.1,label=lab)
ax.axhline(c['lp'],color='k',lw=0.8,ls=':'); t=ax.text(590,c['lp']-0.012,f'LP optimum {c["lp"]:.2f}',ha='right',va='top',fontsize=7)
ax.set_xlim(0,600); ax.set_ylim(0.98,1.8); ax.set_xlabel('control step'); ax.set_ylabel('peak stress ratio'); lg=ax.legend(frameon=False,loc='upper right',fontsize=7)
fig.savefig(P/'fig13_b.pdf',bbox_inches='tight',bbox_extra_artists=[lg,t]); fig.savefig(P/'fig13_b.png',dpi=200,bbox_inches='tight',bbox_extra_artists=[lg,t]); plt.close(fig)
print({p:[round(v,3) for v in S[p]] for p in S}, {k:round(v,3) for k,v in res.items()})
