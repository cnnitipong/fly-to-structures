"""Figure and table body of the comparison with alternative strategies (multi-hazard)."""
import json, numpy as np
from webstyle import *
from pathlib import Path
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
G=[('Local law (this paper)',[('2hop','two-hop law'),('2hop_zoneloss','two-hop, heated members lose devices'),('self','self-only law')]),
   ('Distributed optimisation',[('admm_eq','ADMM, same message rounds'),('admm_quarter','ADMM, quarter of the rounds'),('dmpc','sequential DMPC, two-hop')]),
   ('Centralised optimiser',[('lp','online LP, intact'),('lp_zoneloss','online LP, heated members lose devices'),('lp_lost','online LP, computer lost at fire onset'),('central','centralised gradient')]),
   ('Passive, no actuators',[('none','base design'),('passive_1.25','areas x1.25 (+25% steel)'),('passive_1.5','areas x1.5 (+50% steel)'),('passive_2.0','areas x2 (+100% steel)'),
                             ('protect_0.75','fire protection, steel at 0.75 of rise'),('protect_0.5','fire protection, steel at 0.5 of rise')])]
D={}
for n in ['T1','T2']:
    x=json.load(open(root/f'data/mhx_{n}.json')); b=json.load(open(root/f'data/mhp_{n}.json')); b=b.get('base',b.get('radius=1.5'))
    for k in ['none','self','2hop','central']: x[k]=[[t,nf] for t,nf in b[k]]
    D[n]=x
def stats(n,k):
    r=D[n].get(k)
    if r is None: return None
    t=np.mean([v[0] for v in r]); nf=[v[1] for v in r if v[1] is not None]; return t,(np.mean(nf) if nf else np.nan),sum(1 for v in r if v[0]==20),len(r)
rows=[]; labels=[]; ys=[]; y=0; heads=[]
for gname,items in G:
    heads.append((y,gname)); y+=0.7
    for k,lab in items:
        rows.append(k); labels.append(lab); ys.append(y); y+=1
    y+=0.3
fig,(a,b,c)=plt.subplots(1,3,figsize=(6.9,6.2),sharey=True,gridspec_kw=dict(width_ratios=[1.3,1,0.42],wspace=0.12))
def colr(k): return PINK if k=='2hop' else (INK if k in ('self','2hop_zoneloss') else ('#5c5c5c' if k in ('admm_eq','admm_quarter','dmpc','lp','lp_zoneloss','lp_lost','central') else '#a8a8a6'))
for k,yy in zip(rows,ys):
    for n,dy,hatch in (('T1',-0.19,None),('T2',0.19,'//////')):
        s_=stats(n,k)
        if s_ is None: continue
        col=colr(k); kw=dict(color='white' if hatch else col,ec=col if hatch else INK,lw=0.6,hatch=hatch)
        a.barh(yy+dy,s_[0],0.36,**kw); nf=0 if np.isnan(s_[1]) else s_[1]; b.barh(yy+dy,nf,0.36,**kw)
        a.text(s_[0]+10,yy+dy,f'{s_[0]:.0f}',va='center',fontsize=6.2,color=MUTED)
        b.text(nf+0.3,yy+dy,'–' if np.isnan(s_[1]) else ('0' if nf==0 else f'{nf:.1f}'),va='center',fontsize=6.2,color=PINK if nf==0 else MUTED)
        c.text(0.25 if n=='T1' else 0.75,yy,f'{s_[2]}/{s_[3]}',ha='center',va='center',fontsize=6.6,color=PINK if s_[2] else MUTED,fontweight='bold' if s_[2] else 'normal')
for yy,g in heads: a.text(8,yy,g.upper(),fontsize=6.6,color=PINK,family='DejaVu Sans Mono',va='center',ha='left')
a.set_yticks(ys); a.set_yticklabels(labels,fontsize=7); a.tick_params(axis='y',length=0); a.invert_yaxis(); a.set_xlim(0,720); b.set_xlim(0,20)
a.set_xlabel('mean critical temperature (°C)'); b.set_xlabel('mean failed members')
for ax in (a,b): ax.grid(axis='y',visible=False)
c.set_xlim(0,1); c.set_xticks([]); c.grid(False); c.xaxis.set_label_position('top')
for xx,tt in ((0.25,'T1'),(0.75,'T2')): c.text(xx,-0.3,tt,ha='center',va='center',fontsize=7.5,fontweight='bold')
c.text(0.2,1.012,'cases collapsed',transform=c.transAxes,ha='left',va='bottom',fontsize=7,color=MUTED)
for sp in ('bottom','left'): c.spines[sp].set_visible(False)
c.tick_params(axis='y',length=0); b.tick_params(axis='y',length=0)
from matplotlib.patches import Patch
fig.legend(handles=[Patch(fc=INK,ec=INK,label='T1 (upper bar, solid)'),Patch(fc='white',ec=INK,hatch='//////',label='T2 (lower bar, hatched)')],loc='lower center',ncol=2,fontsize=7,bbox_to_anchor=(0.55,-0.01))
fig.subplots_adjust(bottom=0.13)
label(a,'a',-0.02,1.01); label(b,'b',0.0,1.01); label(c,'c',0.0,1.01)
save(fig,'figMH_m',P)
out={n:{k:stats(n,k) for k in rows} for n in D}; json.dump(out,open(root/'data/mhx_summary.json','w'),indent=1,default=float)
for n in D: print(n,{k:(round(v[0]),None if np.isnan(v[1]) else round(v[1],1),v[2]) for k,v in out[n].items() if v})
