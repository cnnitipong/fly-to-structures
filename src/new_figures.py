"""Additional theory/explanation/result figures: stress-state elevations (Wagner et al. 2020 style, greyscale),
regime map against the LP optimum, communication-radius sweep, and study procedure flowchart."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection; from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle; from pathlib import Path; from model import Truss
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'font.family':'serif'})
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json')); H=json.load(open(root/'data/hop_sweep.json')); P=root/'figures/panels'
CTRL=['self','1hop','2hop','central']; LAB={'self':'self-only','1hop':'1-hop','2hop':'2-hop','central':'centralised'}
MK={'self':'s','1hop':'o','2hop':'^','central':'D'}; GR={'self':'0.7','1hop':'0.5','2hop':'0.25','central':'0.0'}
def save(fig,name,extra=()):
    for ext,kw in (('pdf',{}),('png',{'dpi':200})): fig.savefig(P/f'{name}.{ext}',bbox_inches='tight',bbox_extra_artists=list(extra),**kw)
    plt.close(fig)
# ---------- Fig 9: stress state of T2 marginal case (tension solid, compression dashed, width ~ ratio, over limit black, actuated circled)
r=R['T2']; c=r['cases'][1]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); X=T.nodes; el=T.el
Ad=A.copy(); Ad[c['removed']]*=1e-3; fd=T.forces(Ad); S=T.sens(Ad)
def state(delta): f=fd+S@np.array(delta); rr=np.abs(f)/Ad; rr[c['removed']]=0; return f,rr
def elev(name,delta,label,legend=False):
    f,rr=state(delta); d=np.abs(np.array(delta)); fig=plt.figure(figsize=(6.4,2.6)); ax=fig.add_axes([0.0,0.13,1.0,0.87]); arts=[]
    for e,(i,j) in enumerate(el):
        if e==c['removed']: continue
        col='0.0' if rr[e]>1.0 else ('0.35' if rr[e]>0.5 else '0.75'); lw=0.4+1.8*min(rr[e],1.8)
        ax.plot([X[i,0],X[j,0]],[X[i,1],X[j,1]],color=col,lw=lw,ls='-' if f[e]>=0 else (0,(3,1.5)),solid_capstyle='butt')
    i,j=el[c['removed']]; ax.plot([X[i,0],X[j,0]],[X[i,1],X[j,1]],color='k',lw=1.0,ls=(0,(1,1.5)))
    ax.plot((X[i,0]+X[j,0])/2,(X[i,1]+X[j,1])/2,'kx',ms=7,mew=1.6)
    if d.max()>0:
        sel=np.where(d>0.05*d.max())[0]; mid=(X[el[sel,0]]+X[el[sel,1]])/2; ax.plot(mid[:,0],mid[:,1],'o',ms=4.2,mfc='white',mec='k',mew=0.8)
    ax.plot(X[r['load_nodes'],0],X[r['load_nodes'],1]-0.42,'kv',ms=7)
    ys=sorted(set(X[X[:,0]==0][:,1])); ax.plot([-0.28]*len(ys),ys,'k>',ms=5); ax.plot([-0.42,-0.42],[min(ys)-0.2,max(ys)+0.2],'k-',lw=1.5)
    ax.set_xlim(-0.6,12.4); ax.set_ylim(-0.75,4.75); ax.set_aspect('equal'); ax.axis('off')
    arts.append(ax.text(-0.4,4.45,label,ha='left',va='center',fontsize=8))
    if legend:
        h=[Line2D([],[],color='0.35',lw=1.6,ls='-'),Line2D([],[],color='0.35',lw=1.6,ls=(0,(3,1.5))),Line2D([],[],color='k',lw=3.4),
           Line2D([],[],ls='none',marker='o',mfc='white',mec='k',ms=4.2),Line2D([],[],ls='none',marker='x',color='k',ms=7,mew=1.6)]
        lg=fig.legend(h,['tension','compression','over the limit','actuated member','removed member'],ncol=5,frameon=False,loc='lower center',bbox_to_anchor=(0.5,0.0),handlelength=2.2,columnspacing=1.0,fontsize=8)
    for ext,kw in (('pdf',{}),('png',{'dpi':200})): fig.savefig(P/f'{name}.{ext}',**kw)
    plt.close(fig); return rr
rr0=elev('fig09_a',np.zeros(T.M),f'after member loss: peak ratio {state(np.zeros(T.M))[1].max():.2f}, {int((state(np.zeros(T.M))[1]>1).sum())} members over the limit',legend=True)
rr1=elev('fig09_b',c['self']['delta'],f'after self-only control: peak ratio {max(c["self"]["r"]):.2f}')
rr2=elev('fig09_c',c['2hop']['delta'],f'after 2-hop control: peak ratio {max(c["2hop"]["r"]):.2f}')
# ---------- Fig 10: regime map against LP optimum
pts=[(cc,n) for n in ['T1','T2','T3'] for cc in R[n]['cases']]+[(cc,n+'s') for n in ['T2','T3'] for cc in R[n]['severity']]
lp=np.array([cc['lp'] for cc,_ in pts]); fig,ax=plt.subplots(figsize=(3.1,2.7))
ax.add_patch(Rectangle((0.9,0),0.1,4,color='0.88',lw=0,zorder=0))
for k in CTRL: ax.plot(lp,[cc[k]['final'] for cc,_ in pts],ls='none',marker=MK[k],mfc='white',mec=GR[k],ms=4.5,mew=0.9,label=LAB[k],zorder=3)
ax.plot([0.6,2.7],[0.6,2.7],'k:',lw=0.8); ax.axhline(1,color='k',lw=0.6,ls='--')
t1=ax.text(1.75,1.42,'LP optimum',fontsize=7,rotation=0,ha='left'); ax.annotate('',xy=(1.62,1.62),xytext=(1.74,1.47),arrowprops=dict(arrowstyle='-|>',lw=0.6,color='k',mutation_scale=8))
t2=ax.text(0.95,2.6,'marginal',fontsize=7,rotation=90,ha='center',va='center')
ax.set_xlim(0.6,2.7); ax.set_ylim(0.6,2.9); ax.set_xlabel('LP optimum of the damaged truss'); ax.set_ylabel('final peak stress ratio')
lg=ax.legend(frameon=False,loc='lower right',handletextpad=0.2,fontsize=7); save(fig,'fig10_a',[lg,t1,t2])
hard=[(cc,n) for cc,n in pts if n[:2] in ('T1','T2')]; fig,ax=plt.subplots(figsize=(3.1,2.7))
ax.add_patch(Rectangle((0.9,-1),0.1,3,color='0.88',lw=0,zorder=0))
for k,mk in [('1hop','o'),('2hop','^')]:
    ax.plot([cc['lp'] for cc,_ in hard],[cc['self']['final']-cc[k]['final'] for cc,_ in hard],ls='none',marker=mk,mfc='white',mec=GR[k],ms=4.5,mew=0.9,label=f'self-only minus {LAB[k]}')
ax.axhline(0,color='k',lw=0.6); ax.set_xlim(0.6,2.7); ax.set_ylim(-0.1,1.0); ax.set_xlabel('LP optimum of the damaged truss'); ax.set_ylabel('reduction of final peak ratio')
t3=ax.text(0.95,0.72,'marginal',fontsize=7,rotation=90,ha='center',va='center'); lg=ax.legend(frameon=False,loc='upper right',fontsize=7); save(fig,'fig10_b',[lg,t3])
# ---------- Fig 11: communication radius sweep
hops=['0','1','2','3','4','5','central']; xs=np.arange(7); fig,ax=plt.subplots(figsize=(3.1,2.5)); gaps=[]
for n,ls in [('T1','--'),('T2','-')]:
    for cc in H[n]['cases']:
        g=[cc[h]['final']-cc['central']['final'] for h in hops]; gaps.append(g); ax.plot(xs,g,ls=ls,color='0.55',lw=0.8,marker='o',ms=2.5)
gaps=np.array(gaps); ax.plot(xs,gaps.mean(0),'k-',lw=2,label='mean of 10 hard cases'); ax.axhline(0,color='k',lw=0.6)
ax.set_xticks(xs,['0','1','2','3','4','5','C']); ax.set_xlabel('communication radius (hops; C = centralised)'); ax.set_ylabel('final ratio minus centralised')
ax.plot([],[],color='0.55',lw=0.8,ls='--',label='T1 cases'); ax.plot([],[],color='0.55',lw=0.8,ls='-',label='T2 cases'); lg=ax.legend(frameon=False,fontsize=7); ax.set_ylim(-0.1,1.0); save(fig,'fig11_a',[lg])
fig,ax=plt.subplots(figsize=(3.1,2.5))
for n,mk,ls in [('T1','s','--'),('T2','o','-')]:
    lpm=H[n]['links_per_member']; ax.plot(xs[1:6],[lpm[h] for h in hops[1:6]],marker=mk,ls=ls,color='k',mfc='white',ms=4.5,lw=0.9,label=f'{n}, {R[n]["M"]} members')
    ax.axhline(lpm['central'],color='k',ls=ls,lw=0.6)
ax.set_yscale('log'); ax.set_xticks(xs[1:6]); ax.set_xlim(0.6,5.4); ax.set_xlabel('communication radius (hops)'); ax.set_ylabel('links per member'); ax.set_ylim(0.8,400)
t4=ax.text(0.7,R['T2']['M']*1.15,'centralised, T2',fontsize=7); t5=ax.text(0.7,R['T1']['M']*0.45,'centralised, T1',fontsize=7)
lg=ax.legend(frameon=False,loc='lower right',fontsize=7); save(fig,'fig11_b',[lg,t4,t5])
# ---------- Fig 12: study procedure
fig=plt.figure(figsize=(6.4,2.0)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,20); ax.set_ylim(0,6.2); ax.axis('off'); arts=[]
B=[(0.3,3.5,'1  size members\nfully stressed at 80%'),(7.0,3.5,'2  remove one member\nor two members'),(13.7,3.5,'3  sensitivities $S_{jk}$\nfrom unit elongations'),
   (0.3,0.4,'4  choose mask $\\mathcal{N}_h(k)$\n$h$ = 0, 1, 2 or all'),(7.0,0.4,'5  local updates, Eq. (4)\n600 steps, target 0.95'),(13.7,0.4,'6  compare with LP optimum\nfeasible, marginal, infeasible')]
w,h=6.0,2.3
for x,y,t in B:
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',fc='white',ec='k',lw=0.8)); arts.append(ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8))
def arr(p,q,cs='arc3'): ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=14,lw=0.9,color='k',shrinkA=0,shrinkB=0,connectionstyle=cs))
arr((6.4,4.65),(6.9,4.65)); arr((13.1,4.65),(13.6,4.65)); ax.plot([16.7,16.7,3.3],[3.4,3.1,3.1],'k-',lw=0.9); arr((3.3,3.1),(3.3,2.8)); arr((6.4,1.55),(6.9,1.55)); arr((13.1,1.55),(13.6,1.55))
save(fig,'fig12',arts)
# numbers for prose
d2=gaps[:,2]; print('hop2 gap to central: max |%.3f| mean %.3f; hop1 mean %.3f; hop0 mean %.3f'%(np.abs(d2).max(),d2.mean(),gaps[:,1].mean(),gaps[:,0].mean()))
print('links/member T1',{h:round(H['T1']['links_per_member'][h],1) for h in hops},'T2',{h:round(H['T2']['links_per_member'][h],1) for h in hops})
print('fig9 over-limit after self',int((rr1>1).sum()),'after 2hop',int((rr2>1).sum()),'actuated 2hop',int((np.abs(c['2hop']['delta'])>0.05*np.abs(c['2hop']['delta']).max()).sum()),'actuated self',int((np.abs(c['self']['delta'])>0.05*np.abs(c['self']['delta']).max()).sum()))
mb=[cc['self']['final']-cc['2hop']['final'] for cc,_ in hard if 0.9<cc['lp']<=1.0]; fb=[cc['self']['final']-cc['2hop']['final'] for cc,_ in hard if cc['lp']<=0.9]; ib=[cc['self']['final']-cc['2hop']['final'] for cc,_ in hard if cc['lp']>1.0]
print('benefit 2hop vs self: feasible max %.3f, marginal mean %.3f max %.3f (n=%d), infeasible mean %.3f (n=%d)'%(max(fb),np.mean(mb),max(mb),len(mb),np.mean(ib),len(ib)))
