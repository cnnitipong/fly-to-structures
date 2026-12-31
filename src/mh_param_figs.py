"""Figures and table of the parametric study and the additional case studies (multi-hazard)."""
import json, numpy as np
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from pathlib import Path; import mh_cases as C
from webstyle import *
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
LAB={'radius':'fire zone radius (bays)','stroke':'stroke (yield elongations)','win':'control steps per increment','nfire':'heating increments',
     'target':'target utilisation $r^*$','load':'load ratio in fire','lb':'slenderness $\\bar\\lambda$','actfrac':'fraction actuated','noise':'sensor noise'}
_save=save
def save(fig,name): _save(fig,name,P)
def mean_t(res,k): return float(np.mean([x[0] for x in res[k]]))
D={n:json.load(open(root/f'data/mhp_{n}.json')) for n in ['T1','T2','T3'] if (root/f'data/mhp_{n}.json').exists()}
if (root/'data/mhp_T3b.json').exists(): D['T3'].update(json.load(open(root/'data/mhp_T3b.json')))
for n in D:   # base run counts as the base value of every swept parameter
    for key,v in (('radius',1.5),('stroke',5.0),('win',120),('nfire',8),('target',0.95),('load',1.0),('lb',0.5),('actfrac',1.0),('noise',0.0)):
        if 'base' in D[n] and f'{key}={v}' not in D[n] and any(t.startswith(key+'=') for t in D[n]): D[n][f'{key}={v}']=D[n]['base']
# (g) parametric grid, T2 (lines) and T1 (2-hop, thin)
keys=['radius','stroke','win','nfire','target','load','lb','actfrac','noise']
fig,axs=plt.subplots(3,3,figsize=(6.8,6.2)); out={}
for ax,key in zip(axs.flat,keys):
    for n,lw,alpha in (('T2',1.2,1.0),):
        tags=[t for t in D[n] if t.startswith(key+'=')]; xs=[float(t.split('=')[1]) for t in tags]; o=np.argsort(xs); xs=np.array(xs)[o]; tags=[tags[i] for i in o]
        for k in ['none','self','2hop','central','2hop_brain']:
            st=STY[k]; ys=[mean_t(D[n][t],k) for t in tags]; ax.plot(xs,ys,color=st['c'],ls=st['ls'],marker=st['m'],ms=3.5,lw=lw,label=st['lab'])
            out.setdefault(n,{}).setdefault(key,{})[k]=dict(x=xs.tolist(),y=ys)
    for n in [m for m in D if m!='T2']:
        tags=[t for t in D[n] if t.startswith(key+'=')]
        if len(tags)<2: continue
        xs=np.array([float(t.split('=')[1]) for t in tags]); o=np.argsort(xs)
        if n=='T1': ax.plot(xs[o],[mean_t(D[n][tags[i]],'2hop') for i in o],color=INK,lw=0.8,ls='-',marker='o',ms=2.8,mfc='w',label='2-hop, T1')
        for k in ['none','self','2hop','central','2hop_brain']: out.setdefault(n,{}).setdefault(key,{})[k]=dict(x=xs[o].tolist(),y=[mean_t(D[n][tags[i]],k) for i in o])
    ax.set_xlabel(LAB[key],fontsize=8); ax.set_ylim(0,730); ax.set_yticks([0,200,400,600])
    if key in ('win','nfire'): ax.set_xscale('log',base=2); ax.set_xticks(sorted(set(xs))); ax.set_xticklabels([str(int(v)) for v in sorted(set(xs))])
for ax in axs[:,0]: ax.set_ylabel('mean critical\ntemperature (°C)',fontsize=8)
h,l=axs[0,0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=6,frameon=False,bbox_to_anchor=(0.5,-0.03),fontsize=7.5,handlelength=2.4)
fig.subplots_adjust(hspace=0.55,wspace=0.32,bottom=0.1); save(fig,'figMH_g')
# (i) sensitivity: range of mean critical temperature of 2-hop and self-only over each parameter, per truss
fig,ax=plt.subplots(figsize=(6.6,4.4)); y=0; ticks=[]; tl=[]
for key in keys:
    for n,off in (('T1',-0.3),('T2',0.0),('T3',0.3)):
        if n not in out or key not in out[n]: continue
        for k,c,dy in (('self','#9a9a98',-0.06),('2hop',PINK,0.06)):
            v=out[n][key][k]['y']; ax.plot([min(v),max(v)],[y+off+dy]*2,color=c,lw=2.2,solid_capstyle='butt',marker='|',ms=5,mew=1.2)
        ax.text(712,y+off,n,fontsize=6.5,va='center',color=MUTED,family='DejaVu Sans Mono')
    ticks.append(y); tl.append(LAB[key]); y+=1
ax.set_yticks(ticks); ax.set_yticklabels(tl,fontsize=7.5); ax.invert_yaxis(); ax.set_xlim(0,740); ax.set_xlabel('range of the mean critical temperature over the parameter values (°C)')
ax.plot([],[],color='#9a9a98',lw=2.2,label='self-only'); ax.plot([],[],color=PINK,lw=2.2,label='2-hop'); ax.legend(frameon=False,loc='lower left',fontsize=7.5)
save(fig,'figMH_i')
json.dump(out,open(root/'data/mhp_summary.json','w'),indent=1)
S={n:json.load(open(root/f'data/mhc_{n}.json')) for n in ['B1','R1','F1']}
# case-study table rows
rows=[]
lab={'B1':'B1','R1':'R1','F1':'F1'}
for n in ['B1','R1','F1']:
    cs=S[n]['cases']; nt=len(cs); fire=[c for c in cs if 'tcr' in c]
    imp=lambda k: (100*np.mean([c['impact'][k]['collapse'] for c in cs]), np.mean([c['impact'][k]['failed'] for c in cs]))
    ctrl_col=100*np.mean([c['impact']['2hop']['collapse'] for c in cs]); idl=[c['ideal_tcr'] for c in fire if c.get('ideal_tcr') is not None]
    t=lambda k: f"{np.mean([c['tcr'][k][0] for c in fire]):.0f}" if fire else '--'   # no fire case (B1): dash, not nan
    ids=f"{np.mean(idl):.0f}" if idl else '--'
    rows.append(f"{lab[n]} & {S[n]['M']} & {nt}/{len(fire)} & {imp('none')[1]:.1f} & {imp('none')[0]:.0f} & {imp('self')[0]:.0f} & {ctrl_col:.0f} & "+' & '.join(t(k) for k in ['none','self','2hop','central','2hop_brain'])+f" & {ids} \\\\")
open(root/'tex_es/table_cases.tex','w').write('\n'.join(rows)+'\n\\bottomrule\n'); print(open(root/'tex_es/table_cases.tex').read())
