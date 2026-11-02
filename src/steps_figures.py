"""Theory-step, explanation and all-case result figures (greyscale)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection; from mpl_toolkits.mplot3d.art3d import Line3DCollection
from pathlib import Path; from model import Truss, hop_mask
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.titlesize':9,'font.family':'serif'})
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json')); P=root/'figures/panels'
CTRL=['self','1hop','2hop','central']; LAB={'self':'self-only','1hop':'1-hop','2hop':'2-hop','central':'centralised'}
LS={'self':':','1hop':'--','2hop':'-.','central':'-'}; MK={'self':'s','1hop':'o','2hop':'^','central':'D'}; GR={'self':'0.75','1hop':'0.5','2hop':'0.3','central':'0.0'}
HT={'self':'','1hop':'//','2hop':'xx','central':'..'}
def save(fig,name,extra=()):
    fig.savefig(P/f'{name}.pdf',bbox_inches='tight',bbox_extra_artists=list(extra)); fig.savefig(P/f'{name}.png',dpi=200,bbox_inches='tight',bbox_extra_artists=list(extra)); plt.close(fig)
def segs(r): X=np.array(r['nodes']); return [(X[i],X[j]) for i,j in r['el']]
def draw2d(ax,r,ratio,removed=None,title=None):
    S=segs(r); X=np.array(r['nodes']); lw=0.4+2.2*np.minimum(ratio,2.4)/1.0
    cols=np.where(ratio>1,'0.0',np.where(ratio>0.5,'0.45','0.8'))
    ax.add_collection(LineCollection(S,colors=cols,linewidths=lw))
    if removed is not None: ax.add_collection(LineCollection([S[removed]],colors='k',linewidths=2.5,linestyles=(0,(2,1.5))))
    ax.plot(X[r['load_nodes'],0],X[r['load_nodes'],1],'kv',ms=6); ax.plot([-0.15]*len(set(X[X[:,0]==0][:,1])),sorted(set(X[X[:,0]==0][:,1])),'k>',ms=5)
    ax.set_xlim(-0.6,X[:,0].max()+0.6); ax.set_ylim(-0.6,X[:,1].max()+0.6); ax.set_aspect('equal'); ax.axis('off')
    if title: return ax.text(0,X[:,1].max()+0.5,title,fontsize=8)
# ---------- Fig T (theory steps) on T2, case 0
CASE=1
r=R['T2']; c=r['cases'][CASE]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); SA=r['SA']
f0=np.array(r['f0']); r_int=np.abs(f0)/SA
A_d=A.copy(); A_d[c['removed']]*=1e-3; f_d=T.forces(A_d); r_dmg=np.abs(f_d)/(A_d*SA); r_dmg[c['removed']]=0; S=T.sens(A_d)
fig,ax=plt.subplots(figsize=(6.4,2.3)); t=draw2d(ax,r,r_int,title=f'step 1: intact truss, peak stress ratio {r_int.max():.2f} (line width and darkness: stress ratio)'); save(fig,'fig05_a',[t])
fig,ax=plt.subplots(figsize=(6.4,2.3)); t=draw2d(ax,r,r_dmg,c['removed'],title=f'step 2: member removed (dashed), peak stress ratio {r_dmg.max():.2f}, LP optimum {c["lp"]:.2f}, {int((r_dmg>1).sum())} member{"s" if (r_dmg>1).sum()!=1 else ""} over the limit (black)'); save(fig,'fig05_b',[t])
# sensitivity vs hop distance
NB=T.NB; M=T.M; dist=np.full((M,M),99);
for k in range(M):
    seen={k}; frontier=[k]; dist[k,k]=0; d=0
    while frontier and d<6:
        d+=1; nxt=[j for i in frontier for j in np.where(NB[i])[0] if j not in seen]
        for j in nxt: seen.add(j); dist[k,j]=d
        frontier=list(set(nxt))
absS=np.abs(S)/np.abs(np.diag(S))[None,:]   # |S_jk| relative to own |S_kk|
hops=range(0,6); med=[np.median(absS[dist==h]) for h in hops]; q75=[np.percentile(absS[dist==h],75) for h in hops]; q25=[np.percentile(absS[dist==h],25) for h in hops]
json.dump({'hop':list(hops),'median':med,'q25':q25,'q75':q75},open(root/'data/sensitivity_vs_hop.json','w'))
fig,ax=plt.subplots(figsize=(3.1,2.5)); ax.plot(hops,med,'ko-',mfc='white',lw=1,label='median'); ax.fill_between(hops,q25,q75,color='0.8',label='interquartile range')
ax.set_yscale('log'); ax.set_xlabel('hop distance between members $j$ and $k$'); ax.set_ylabel('$|S_{jk}|\\,/\\,|S_{kk}|$'); lg=ax.legend(frameon=False); save(fig,'fig05_c',[lg])
# degree distribution (links per member) for the three trusses
fig,ax=plt.subplots(figsize=(3.1,2.5))
for n,ls,mk in zip(['T1','T2','T3'],[':','-','--'],['s','o','^']):
    rr=R[n]; TT=Truss(tuple(rr['shape']),rr['load_nodes']); deg=TT.NB.sum(1); v,cnt=np.unique(deg,return_counts=True)
    ax.plot(v,cnt/cnt.sum(),ls=ls,marker=mk,color='k',mfc='white',lw=0.9,ms=4,label=f'{n}, mean {deg.mean():.1f}')
ax.set_xlabel('one-hop neighbours per member'); ax.set_ylabel('fraction of members'); ax.set_ylim(0,0.62); lg=ax.legend(frameon=False,loc='upper right'); save(fig,'fig05_d',[lg])
# ---------- Fig E (explanation): per-member stress ratio before/after around the damage, T2 case 0
near=np.where(dist[c['removed']]<=2)[0]; near=near[np.argsort(-r_dmg[near])][:16]
r1=np.array(c['1hop']['r']); rc=np.array(c['central']['r']); x=np.arange(len(near)); w=0.27
fig,ax=plt.subplots(figsize=(6.4,2.5))
ax.bar(x-w,r_dmg[near],w,color='white',edgecolor='k',lw=0.6,label='after member loss'); ax.bar(x,r1[near],w,color='0.55',edgecolor='k',lw=0.6,label='after 1-hop control'); ax.bar(x+w,rc[near],w,color='white',edgecolor='k',hatch='..',lw=0.6,label='after centralised control')
ax.axhline(1,color='k',ls='--',lw=0.8); ax.set_xticks(x,[f'm{int(m)}' for m in near],fontsize=7); ax.set_ylabel('stress ratio'); ax.set_xlabel('members within two hops of the removed member, sorted by overload')
lg=ax.legend(frameon=False,ncol=3,loc='upper right'); ax.set_ylim(0,max(r_dmg[near].max(),1)*1.25); save(fig,'fig06_a',[lg])
# actuation signs around damage: delta for the same members
d1=np.array(c['1hop']['delta']); dc=np.array(c['central']['delta'])
fig,ax=plt.subplots(figsize=(6.4,2.2)); ax.bar(x-w/2,d1[near],w,color='0.55',edgecolor='k',lw=0.6,label='1-hop'); ax.bar(x+w/2,dc[near],w,color='white',edgecolor='k',hatch='..',lw=0.6,label='centralised')
ax.axhline(0,color='k',lw=0.6); ax.set_xticks(x,[f'm{int(m)}' for m in near],fontsize=7); ax.set_ylabel('actuator elongation $\\delta_k$ (yield elongations)'); lg=ax.legend(frameon=False,ncol=2); save(fig,'fig06_b',[lg])
# ---------- Fig 3D before/after on T3
r3=R['T3']; c3=r3['cases'][0]; T3=Truss(tuple(r3['shape']),r3['load_nodes']); A3=np.array(r3['A']); A3[c3['removed']]*=1e-3; f3=T3.forces(A3); rd3=np.abs(f3)/(A3*r3['SA']); rd3[c3['removed']]=0; ra3=np.array(c3['1hop']['r'])
def draw3d(name,ratio,txt):
    fig=plt.figure(figsize=(3.3,2.6)); ax=fig.add_subplot(projection='3d'); S3=segs(r3); X=np.array(r3['nodes'])
    order=np.argsort(ratio); cols=np.where(ratio>1,'0.0',np.where(ratio>0.5,'0.45','0.85')); lw=0.3+2.0*np.minimum(ratio,2)
    ax.add_collection(Line3DCollection([S3[e] for e in order],colors=cols[order],linewidths=lw[order]))
    ax.add_collection(Line3DCollection([S3[c3['removed']]],colors='k',linewidths=2.5,linestyles=(0,(2,1.5))))
    ax.set_xlim(0,6);ax.set_ylim(0,2);ax.set_zlim(0,2); ax.set_box_aspect((6,2,2)); ax.view_init(22,-58); ax.set_xticks([0,2,4,6]);ax.set_yticks([0,2]);ax.set_zticks([0,2]); ax.tick_params(pad=-3)
    ax.set_xlabel('x',labelpad=-6);ax.set_ylabel('y',labelpad=-6);ax.set_zlabel('z',labelpad=-6); t=ax.text2D(0.02,0.95,txt,transform=ax.transAxes,fontsize=8); save(fig,name,[t])
draw3d('fig08_a',rd3,f'T3 after member loss: peak ratio {rd3.max():.2f}, {int((rd3>1).sum())} member{"s" if (rd3>1).sum()!=1 else ""} over the limit'); draw3d('fig08_b',ra3,f'T3 after 1-hop control: peak ratio {ra3.max():.3f}')
print('hop medians',np.round(med,3),'near members',near.tolist(),'overloaded T2',int((r_dmg>1).sum()),'overloaded T3',int((rd3>1).sum()))
