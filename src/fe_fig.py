"""Figure of the nonlinear (OpenSees) verification."""
import json, numpy as np
from webstyle import *
from pathlib import Path
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
M=json.load(open(root/'data/fe_member.json'))
def _lin(n):
    if n in ('T1','T2','T3'):
        d=json.load(open(root/f'data/mhp_{n}.json')); d=d.get('base',d.get('radius=1.5')); return {k:[x[0] for x in v] for k,v in d.items()}
    cs=[c for c in json.load(open(root/f'data/mhc_{n}.json'))['cases'] if 'tcr' in c]; return {k:[c['tcr'][k][0] for c in cs] for k in cs[0]['tcr']}
FE={}
for n in ['T1','T2','F1']:
    D={}
    for suf in ('','_a','_b','_n'):
        p=root/f'data/fe_{n}{suf}.json'
        if p.exists(): D.update(json.load(open(p)))
    if D:
        L=_lin(n)
        for v in D.values(): v['t_lin']=L[v['ctrl']][v['case']]
        FE[n]=D
fig=plt.figure(figsize=(6.9,2.9)); gs=fig.add_gridspec(1,3,width_ratios=[1.05,1,1],wspace=0.42)
# (a) one restrained member
ax=fig.add_subplot(gs[0]); t,n=np.array(M['locked']).T; ax.plot(t,-n,color=INK,lw=1.4,label='actuator locked')
t2,n2=np.array(M['active']).T; ax.plot(t2,-n2,color=PINK,lw=1.6,label='actuator retracting')
tl,nl=np.array(M['linear_restrained']).T; m_=tl<=170; ax.plot(tl[m_],-nl[m_],color=MUTED,lw=1.0,ls='--',label='linear, restrained')
tc,nc=np.array(M['capacity_fe']).T; ax.plot(tc,-nc,color=MUTED,lw=1.0,ls=':',label='buckling resistance')
ax.set_xlim(20,600); ax.set_ylim(-0.05,1.45); ax.set_xlabel('member temperature (°C)'); ax.set_ylabel('compression / $f_yA$')
ax.legend(fontsize=6.2,loc='upper right',handlelength=1.8); label(ax,'a',-0.2,1.03)
# (b) FE against linear critical temperature, case by case
ax=fig.add_subplot(gs[1]); MK={'none':('o','white','#8a8a8a'),'self':('v','#bdbdbb',MID),'2hop':('o',INK,INK)}
rng=np.random.default_rng(2)
for name,D in FE.items():
    for v in D.values():
        m,fc,ec=MK[v['ctrl']]; j=rng.uniform(-8,8,2)
        ax.scatter(v['t_lin']+j[0],v['t_fe']+j[1],s=20,marker=m,facecolors=fc,edgecolors=ec,linewidths=0.8,zorder=3)
ax.plot([0,720],[0,720],color=LIGHT,lw=0.9,zorder=1); ax.fill_between([0,720],[-50,670],[50,770],color='#f3f3f1',zorder=0,lw=0)
ax.set_xlim(0,720); ax.set_ylim(0,720); ax.set_xticks([20,200,400,600]); ax.set_yticks([20,200,400,600]); ax.set_xticklabels(['col.','200','400','600']); ax.set_yticklabels(['col.','200','400','600'])
ax.set_xlabel('linear model (°C)'); ax.set_ylabel('OpenSees (°C)')
ax.legend(handles=[Line2D([],[],ls='',marker='o',mfc='white',mec='#8a8a8a',label='no control'),Line2D([],[],ls='',marker='v',mfc='#bdbdbb',mec=MID,label='self-only'),
                   Line2D([],[],ls='',marker='o',mfc=INK,mec=INK,label='2-hop'),Line2D([],[],color='#f3f3f1',lw=6,label='within 50 °C')],fontsize=6.2,loc='upper left',handlelength=1.2)
label(ax,'b',-0.2,1.03)
# (c) mean critical temperature, linear (open) and OpenSees (filled)
ax=fig.add_subplot(gs[2]); ks=['none','self','2hop']; names=list(FE); x=np.arange(len(names)); COL={'none':'#8a8a8a','self':MID,'2hop':INK}; MKR={'none':'o','self':'v','2hop':'o'}
for i,k in enumerate(ks):
    for j,n in enumerate(names):
        v=[q for q in FE[n].values() if q['ctrl']==k]
        if not v: continue
        a_=np.mean([q['t_lin'] for q in v]); b_=np.mean([q['t_fe'] for q in v]); xx=j+(i-1)*0.25
        ax.plot([xx,xx],[a_,b_],color=COL[k],lw=1.0,zorder=2)
        ax.scatter([xx],[a_],s=26,marker=MKR[k],facecolors='white',edgecolors=COL[k],linewidths=1.0,zorder=3)
        ax.scatter([xx],[b_],s=26,marker=MKR[k],facecolors=COL[k],edgecolors=COL[k],linewidths=1.0,zorder=4)
ax.set_xticks(x); ax.set_xticklabels([f"{n}\n({len({q['case'] for q in FE[n].values()})} cases)" for n in names],fontsize=7); ax.set_xlim(-0.5,len(names)-0.5)
ax.set_ylabel('mean critical temperature (°C)'); ax.grid(axis='x',visible=False); ax.set_ylim(0,520)
ax.legend(handles=[Line2D([],[],ls='',marker='o',mfc='white',mec=INK,label='linear model'),Line2D([],[],ls='',marker='o',mfc=INK,mec=INK,label='OpenSees')]+
          [Line2D([],[],ls='',marker=MKR[k],mfc=COL[k],mec=COL[k],label=STY[k]['lab']) for k in ks],fontsize=6.0,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=3,handlelength=1.0,columnspacing=0.6)
label(ax,'c',-0.2,1.03)
save(fig,'figFE',P)
out={}
for n,D in FE.items():
    for k in ks:
        v=[x for x in D.values() if x['ctrl']==k]
        out[f'{n}_{k}']=dict(n=len(v),lin=float(np.mean([x['t_lin'] for x in v])),fe=float(np.mean([x['t_fe'] for x in v])),within50=sum(abs(x['t_fe']-x['t_lin'])<=50 for x in v),
                             fe_failed=[x['nf_fe'] for x in v])
json.dump(out,open(root/'data/fe_summary.json','w'),indent=1); print(json.dumps(out,indent=0))
