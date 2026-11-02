import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection; from matplotlib.collections import LineCollection
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch; from pathlib import Path
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.titlesize':9,'font.family':'serif'})
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json')); P=root/'figures/panels'; P.mkdir(parents=True,exist_ok=True)
CTRL=['self','1hop','2hop','central']; LAB={'self':'self-only (0-hop)','1hop':'1-hop neighbours','2hop':'2-hop neighbours','central':'centralised'}
LS={'self':':','1hop':'--','2hop':'-.','central':'-'}; MK={'self':'s','1hop':'o','2hop':'^','central':'D'}; HT={'self':'','1hop':'//','2hop':'xx','central':'..'}
GR={'self':'0.75','1hop':'0.5','2hop':'0.3','central':'0.0'}
def save(fig,name,extra=()):
    fig.savefig(P/f'{name}.pdf',bbox_inches='tight',bbox_extra_artists=list(extra)); fig.savefig(P/f'{name}.png',dpi=200,bbox_inches='tight',bbox_extra_artists=list(extra)); plt.close(fig)
def segs(r,nodes=None):
    X=np.array(nodes if nodes is not None else r['nodes']); el=np.array(r['el']); return [(X[i],X[j]) for i,j in el]
# ---- Fig 1a: 3D truss, removed member and its 1-hop / 2-hop neighbourhood
r=R['T3']; X=np.array(r['nodes']); el=np.array(r['el']); M=len(el); rem=r['cases'][0]['removed']
inc=np.zeros((M,r['N']),bool); inc[np.arange(M),el[:,0]]=True; inc[np.arange(M),el[:,1]]=True; NB=(inc@inc.T.astype(int))>0; np.fill_diagonal(NB,False)
h1=NB[rem]; h2=(NB[h1].any(0))&~h1; h2[rem]=False
fig=plt.figure(figsize=(3.3,2.8)); ax=fig.add_subplot(projection='3d')
S=segs(r);
for sel,col,lw,ls in [(~(h1|h2),'0.82',0.6,'-'),(h2,'0.5',1.2,'-'),(h1,'0.1',1.8,'-')]:
    sel=sel.copy(); sel[rem]=False; ax.add_collection(Line3DCollection([S[e] for e in np.where(sel)[0]],colors=col,linewidths=lw,linestyles=ls))
ax.add_collection(Line3DCollection([S[rem]],colors='k',linewidths=2.5,linestyles=(0,(2,1.5))))
for n in r['load_nodes']: ax.quiver(X[n,0],X[n,1],X[n,2]+0.9,0,0,-0.8,color='k',arrow_length_ratio=0.35,linewidth=1.2)
ax.set_xlim(0,6);ax.set_ylim(0,2);ax.set_zlim(0,2); ax.set_box_aspect((6,2,2)); ax.view_init(22,-58)
ax.set_xticks([0,2,4,6]);ax.set_yticks([0,2]);ax.set_zticks([0,2]); ax.set_xlabel('x',labelpad=-6);ax.set_ylabel('y',labelpad=-6);ax.set_zlabel('z',labelpad=-6)
ax.tick_params(pad=-3)
from matplotlib.lines import Line2D
lg=ax.legend([Line2D([],[],c='k',lw=2.5,ls=(0,(2,1.5))),Line2D([],[],c='0.1',lw=1.8),Line2D([],[],c='0.5',lw=1.2),Line2D([],[],c='0.82',lw=.6)],['removed member','1-hop neighbours','2-hop neighbours','other members'],loc='upper center',bbox_to_anchor=(0.5,0.12),ncol=2,frameon=False)
save(fig,'fig01_a',[lg])
# ---- Fig 1b: control-law flowchart
fig=plt.figure(figsize=(3.3,2.8)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,10.6); ax.set_ylim(0,10); ax.axis('off')
boxes={'s':(1.2,8.3,'force sensor $f_k$'),'o':(1.2,6.0,'overload signal\n$e_k=\\max(0,|f_k|/f_{a,k}-1)$'),'n':(6.3,6.0,'signals $e_j$ heard\nfrom members $j\\in\\mathcal{N}_h(k)$'),
       'u':(4.0,3.5,'update $\\Delta\\delta_k=-\\eta\\sum_{j} e_j\\,\\mathrm{sgn}(f_j)\\,S_{jk}$'),'a':(4.0,1.0,'length actuator $\\delta_k$')}
arts=[]
for k,(x,y,t) in boxes.items():
    w=4.2 if k in 'uon' else 3.4; w=5.6 if k=='u' else w; w=4.1 if k=='n' else w; x0=x-w/2 if k in 'ua' else x-1.2
    b=FancyBboxPatch((x0 if k in 'ua' else x-0.1,y-0.65),w,1.3,boxstyle='round,pad=0.1',fc='white',ec='k',lw=0.8); ax.add_patch(b)
    arts.append(ax.text(x0+w/2 if k in 'ua' else x-0.1+w/2,y,t,ha='center',va='center',fontsize=7.5 if k=='n' else 8))
def arrow(p,q): ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=16,lw=0.8,color='k',shrinkA=2,shrinkB=2))
arrow((2.8,7.55),(2.8,6.75)); arrow((2.8,5.25),(3.0,4.3)); arrow((8.0,5.25),(6.2,4.3)); arrow((4.0,2.75),(4.0,1.75)); arrow((5.3,6.0),(6.1,6.0))
arrow((0.7,1.0),(0.7,8.3)); arrow((0.7,8.3),(1.05,8.3)); arts.append(ax.text(0.25,4.6,'structure responds, $f=f_d+S\\,\\delta$',rotation=90,ha='center',va='center',fontsize=8))
save(fig,'fig01_b',arts)

CASE=1  # marginal case of T2 (LP optimum 0.98) used for the detailed views
def cat(lp): return 'infeasible' if lp>1.0 else ('marginal' if lp>0.9 else 'feasible')
# ---- Fig 2a: convergence curves on T2, marginal case, with LP optimum
r=R['T2']; c=r['cases'][CASE]; fig,ax=plt.subplots(figsize=(3.1,2.5))
for k in CTRL: ax.plot(c[k]['hist'],ls=LS[k],color=GR[k],lw=1.2,label=LAB[k])
ax.axhline(1,color='k',lw=0.6); ax.axhline(c['lp'],color='k',lw=0.8,ls=(0,(1,1))); t=ax.text(300,c['lp']-0.02,f'LP optimum {c["lp"]:.2f}',fontsize=7,va='top',ha='center')
ax.set_xlabel('control step'); ax.set_ylabel('peak stress ratio'); ax.set_ylim(0.8,1.8); ax.set_xlim(0,600)
lg=ax.legend(frameon=False); save(fig,'fig02_a',[lg,t])
# ---- Fig 2b / 7a: per-case finals with LP optimum, T2 and T1
def percase(name,fname):
    cases=R[name]['cases']; idx=np.arange(len(cases)); fig,ax=plt.subplots(figsize=(3.1,2.5))
    for k in CTRL: ax.plot(idx,[cc[k]['final'] for cc in cases],ls='none',marker=MK[k],color=GR[k],mfc='white',ms=5,label=LAB[k])
    ax.plot(idx,[cc['lp'] for cc in cases],'k_',ms=12,mew=1.5,label='LP optimum')
    ax.axhline(1,color='k',lw=0.6,ls='--'); ax.set_xlabel(f'damage case ({name}), ordered by severity'); ax.set_ylabel('final peak stress ratio'); ax.set_xticks(idx)
    ax.set_ylim(0.6,2.9); lg=ax.legend(frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(0.5,1.0),handletextpad=0.2,columnspacing=0.7,fontsize=7); save(fig,fname,[lg])
percase('T2','fig02_b'); percase('T1','fig07_a')
# ---- Fig 7b/7c: steps and actuation per case, T2
cases=R['T2']['cases']; idx=np.arange(len(cases))
fig,ax=plt.subplots(figsize=(3.1,2.5))
for k in CTRL:
    st=[cc[k]['conv'] if cc[k]['conv'] is not None else 600 for cc in cases]; ax.plot(idx,st,ls='none',marker=MK[k],color=GR[k],mfc='white',ms=5,label=LAB[k])
ax.axhline(600,color='k',lw=0.6,ls=':'); t=ax.text(0,612,'not solved within 600 steps',fontsize=7,va='bottom'); ax.set_ylim(0,700); ax.set_xlabel('damage case (T2)'); ax.set_ylabel('steps to peak ratio $\\leq$ 1'); ax.set_xticks(idx)
lg=ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=4,handletextpad=0.2,columnspacing=0.7,fontsize=7); save(fig,'fig07_b',[lg,t])
fig,ax=plt.subplots(figsize=(3.1,2.5))
for k in CTRL: ax.plot(idx,[cc[k]['act'] for cc in cases],ls='none',marker=MK[k],color=GR[k],mfc='white',ms=5,label=LAB[k])
ax.set_xlabel('damage case (T2)'); ax.set_ylabel('total actuation $\\sum_k|\\delta_k|$ (yield elongations)'); ax.set_xticks(idx); ax.set_yscale('log'); ax.set_ylim(0.5,400)
lg=ax.legend(frameon=False,ncol=4,loc='lower center',bbox_to_anchor=(0.5,1.0),handletextpad=0.2,columnspacing=0.7); save(fig,'fig07_c',[lg])
# ---- Fig 3a: T2 truss, actuation of 1-hop, marginal case
r=R['T2']; c=r['cases'][CASE]; X=np.array(r['nodes']); d=np.abs(np.array(c['1hop']['delta'])); rr=np.array(c['1hop']['r'])
fig,ax=plt.subplots(figsize=(6.4,2.6)); S=segs(r)
ax.add_collection(LineCollection(S,colors='0.7',linewidths=0.6)); sel=d>0.02*d.max()
ax.add_collection(LineCollection([S[e] for e in np.where(sel)[0]],colors='0.2',linewidths=0.5+6*d[sel]/d.max()))
ax.add_collection(LineCollection([S[c['removed']]],colors='k',linewidths=2.5,linestyles=(0,(2,1.5))))
ax.plot(X[r['load_nodes'],0],X[r['load_nodes'],1],'kv',ms=6); ax.set_xlim(-0.5,12.5); ax.set_ylim(-0.6,5.0); ax.set_aspect('equal'); ax.axis('off')
t=ax.text(0,4.5,f"line width: 1-hop actuator elongation (max {d.max():.2f} yield elongations); final peak ratio {rr.max():.3f}",fontsize=8); save(fig,'fig03_a',[t])
# ---- Fig 3b: final ratio vs links, mean over marginal+infeasible cases, with LP reference
fig,ax=plt.subplots(figsize=(3.1,2.5)); names=['T1','T2']
for n,mk,ls,col in zip(names,['s','o'],['--','-'],['0.5','0.0']):
    cs=[cc for cc in R[n]['cases'] if cc['lp']>0.9]; xs=[max(R[n]['links'][k],1) for k in CTRL]; ys=[np.mean([cc[k]['final'] for cc in cs]) for k in CTRL]
    ax.plot(xs,ys,marker=mk,color=col,ls=ls,lw=0.9,mfc='white',label=f'{n}, {len(cs)} hard cases'); ax.axhline(np.mean([cc['lp'] for cc in cs]),color=col,lw=0.8,ls=(0,(1,1)))
ax.set_xscale('log'); ax.set_xlabel('communication links (0-hop plotted at 1)'); ax.set_ylabel('mean final peak stress ratio'); ax.axhline(1,color='k',lw=0.6,ls='--')
t=ax.text(1.2,np.mean([cc['lp'] for cc in R['T1']['cases'] if cc['lp']>0.9])+0.02,'dotted: LP optimum',fontsize=7); lg=ax.legend(frameon=False,loc='upper right'); save(fig,'fig03_b',[lg,t])
# ---- Fig 3c: actuation per mask, mean over cases solved by all masks
fig,ax=plt.subplots(figsize=(3.1,2.5)); x=np.arange(3); w=0.2; names=['T1','T2','T3']
for i,k in enumerate(CTRL):
    v=[]
    for n in names:
        cs=[cc for cc in R[n]['cases'] if all(cc[kk]['conv'] is not None for kk in CTRL)]; v.append(np.mean([cc[k]['act'] for cc in cs]))
    ax.bar(x+(i-1.5)*w,v,w,color='white',edgecolor='k',hatch=HT[k],lw=0.6,label=LAB[k])
ax.set_xticks(x,[f"{n}\n{len([cc for cc in R[n]['cases'] if all(cc[kk]['conv'] is not None for kk in CTRL)])} solved cases" for n in names],fontsize=7); ax.set_ylabel('mean total actuation (yield elongations)'); ax.set_ylim(0,30); lg=ax.legend(frameon=False,loc='upper right'); save(fig,'fig03_c',[lg])
# ---- Fig 4a: robustness on T2 (noise, dropout) for 1-hop, mean over cases and worst
fig,ax=plt.subplots(figsize=(3.1,2.5)); keys=['1hop','1hop_noise0.05','1hop_noise0.1','1hop_drop0.2','1hop_drop0.5']; labs=['nominal','noise 5%','noise 10%','dropout 20%','dropout 50%']
cs=[cc for cc in R['T2']['cases'] if cc['lp']<=1.0]
v=[np.mean([cc[k]['final'] for cc in cs]) for k in keys]; vm=[np.max([cc[k]['final'] for cc in cs]) for k in keys]
ax.bar(range(5),v,0.6,color='white',edgecolor='k',hatch='//',lw=0.6,label=f'mean, {len(cs)} feasible cases'); ax.plot(range(5),vm,'kD',ms=4,mfc='white',label='worst case')
ax.axhline(1,color='k',lw=0.6,ls='--'); ax.set_xticks(range(5),labs,rotation=25,ha='right'); ax.set_ylabel('final peak stress ratio (1-hop, T2)'); ax.set_ylim(0.8,1.3)
lg=ax.legend(frameon=False,loc='upper left'); save(fig,'fig04_a',[lg])
# ---- Fig 4b: two members removed, per mask, T2 and T3, with LP
fig,ax=plt.subplots(figsize=(3.1,2.5)); x2=np.arange(2)
for i,k in enumerate(CTRL):
    v=[np.mean([cc[k]['final'] for cc in R[n]['severity']]) for n in ['T2','T3']]; ax.bar(x2+(i-1.5)*w,v,w,color='white',edgecolor='k',hatch=HT[k],lw=0.6,label=LAB[k])
for j,n in enumerate(['T2','T3']): ax.plot([j-0.4,j+0.4],[np.mean([cc['lp'] for cc in R[n]['severity']])]*2,'k:',lw=1)
ax.axhline(1,color='k',lw=0.6,ls='--'); ax.set_xticks(x2,[f"T2, {len(R['T2']['severity'])} cases",f"T3, {len(R['T3']['severity'])} cases"]); ax.set_ylabel('mean final peak stress ratio'); ax.set_ylim(0,1.7)
t=ax.text(0.5,1.55,'dotted: LP optimum',fontsize=7,ha='center'); lg=ax.legend(frameon=False,ncol=4,loc='lower center',bbox_to_anchor=(0.5,1.0),handletextpad=0.2,columnspacing=0.6,fontsize=7); save(fig,'fig04_b',[lg,t])
# ---- Fig 3d: 3D T3 final actuation
r=R['T3']; c=r['cases'][0]; d=np.abs(np.array(c['1hop']['delta'])); fig=plt.figure(figsize=(3.3,2.8)); ax=fig.add_subplot(projection='3d'); S=segs(r)
ax.add_collection(Line3DCollection(S,colors='0.85',linewidths=0.4)); sel=d>0.01*d.max()
ax.add_collection(Line3DCollection([S[e] for e in np.where(sel)[0]],colors='0.2',linewidths=0.4+4*d[sel]/d.max()))
ax.add_collection(Line3DCollection([S[c['removed']]],colors='k',linewidths=2.5,linestyles=(0,(2,1.5))))
ax.set_xlim(0,6);ax.set_ylim(0,2);ax.set_zlim(0,2); ax.set_box_aspect((6,2,2)); ax.view_init(22,-58); ax.set_xticks([0,2,4,6]);ax.set_yticks([0,2]);ax.set_zticks([0,2]); ax.tick_params(pad=-3)
ax.set_xlabel('x',labelpad=-6);ax.set_ylabel('y',labelpad=-6);ax.set_zlabel('z',labelpad=-6)
t=ax.text2D(0.0,0.98,f'1-hop actuation, max {d.max():.2f} yield elongations; final ratio {max(c["1hop"]["r"]):.3f}',transform=ax.transAxes,fontsize=8); save(fig,'fig03_d',[t])
# ---- numbers for manuscript (by feasibility category)
num={}
for n in ['T1','T2','T3']:
    cs=R[n]['cases']; d={'N':R[n]['N'],'M':R[n]['M'],'links':R[n]['links'],'mass':R[n]['mass'],'cases':len(cs),'r0':float(np.mean([cc['r0'] for cc in cs])),'r0_range':[float(min(cc['r0'] for cc in cs)),float(max(cc['r0'] for cc in cs))]}
    for g in ['feasible','marginal','infeasible']:
        sub=[cc for cc in cs if cat(cc['lp'])==g]; d[g]={'n':len(sub)}
        if sub:
            d[g]['lp']=float(np.mean([cc['lp'] for cc in sub]))
            for k in CTRL+(['1hop_noise0.05','1hop_noise0.1','1hop_drop0.2','1hop_drop0.5'] if n=='T2' else []):
                cv=[cc[k]['conv'] for cc in sub]; ok=[x is not None for x in cv]
                d[g][k]={'final':float(np.mean([cc[k]['final'] for cc in sub])),'worst':float(np.max([cc[k]['final'] for cc in sub])),'solved':int(sum(ok)),'steps':float(np.median([x for x in cv if x is not None])) if any(ok) else None,'act':float(np.mean([cc[k]['act'] for cc in sub]))}
    sv=R[n]['severity']
    if sv:
        d['sev']={'n':len(sv),'r0':float(np.mean([cc['r0'] for cc in sv])),'lp':float(np.mean([cc['lp'] for cc in sv])),'n_feasible':int(sum(cc['lp']<=1 for cc in sv))}
        for k in CTRL: d['sev'][k]={'final':float(np.mean([cc[k]['final'] for cc in sv])),'worst':float(np.max([cc[k]['final'] for cc in sv])),'solved':int(sum(cc[k]['conv'] is not None for cc in sv)),'act':float(np.mean([cc[k]['act'] for cc in sv]))}
    num[n]=d
json.dump(num,open(root/'data/numbers.json','w'),indent=1)
