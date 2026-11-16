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
# (h) case-study structures (clear 2D drawings with legends) and results
from matplotlib.lines import Line2D
S={n:json.load(open(root/f'data/mhc_{n}.json')) for n in ['B1','R1','F1']}
fig=plt.figure(figsize=(6.9,7.6)); gs=fig.add_gridspec(3,2,height_ratios=[0.95,1.35,1.15],hspace=0.42,wspace=0.12)
from matplotlib.patches import Polygon, Circle
def member_lines(ax,T,X,f0,r0):
    for (a_,b_),ff,rr in zip(T.el,f0,r0):
        ax.plot(*zip(X[a_],X[b_]),color=MID if rr>0.5 else '#a8a8a6',lw=0.5+1.6*min(rr,1),ls=(0,(3,2)) if ff<0 else '-',zorder=2)
def pin(ax,x,y,s=0.32,roller=False):
    ax.add_patch(Polygon([[x,y],[x-s*0.7,y-s],[x+s*0.7,y-s]],closed=True,fc='white',ec=INK,lw=0.9,zorder=5))
    yb=y-s
    if roller:
        for dx in (-0.22*s*2,0.22*s*2): ax.add_patch(Circle((x+dx,yb-0.09),0.08,fc='white',ec=INK,lw=0.8,zorder=5))
        yb-=0.18
    ax.plot([x-s,x+s],[yb,yb],color=INK,lw=0.9,zorder=5)
    for k in range(5): xx=x-s+k*s/2; ax.plot([xx,xx-0.12],[yb,yb-0.12],color=INK,lw=0.6,zorder=5)
H_mem=[Line2D([],[],color=MID,lw=1.6,label='tension'),Line2D([],[],color=MID,lw=1.6,ls=(0,(3,2)),label='compression'),Line2D([],[],color='#a8a8a6',lw=0.7,label='thin line: low stress ratio')]
# B1, full width
n='B1'; T=C.STRUCT[n](); X=T.nodes; A=np.array(S[n]['A']); f0=T.forces(A); r0=np.abs(f0)/A
ax=fig.add_subplot(gs[0,:]); member_lines(ax,T,X,f0,r0)
pin(ax,0,0); pin(ax,12,0,roller=True)
ld=np.where(np.abs(T.F[1::2])>0)[0]
for k in ld: ax.annotate('',xy=(X[k,0],-0.85),xytext=(X[k,0],-0.06),arrowprops=dict(arrowstyle='-|>',color=PINK,lw=1.1,mutation_scale=8),zorder=6)
ax.text(6,-1.12,'deck load $P$ at every bottom-chord node (hung from the deck, acting downward)',ha='center',va='top',fontsize=6.8,color=PINK)
ax.annotate('',xy=(0,1.95),xytext=(12,1.95),arrowprops=dict(arrowstyle='<->',color=MUTED,lw=0.7)); ax.text(6,2.05,'12 panels',ha='center',va='bottom',fontsize=6.8,color=MUTED)
ax.text(-0.75,-0.25,'pin',ha='right',va='center',fontsize=6.5,color=MUTED); ax.text(12.75,-0.25,'roller',ha='left',va='center',fontsize=6.5,color=MUTED)
ax.set_xlim(-1.5,13.6); ax.set_ylim(-1.6,2.4); ax.set_aspect('equal'); ax.axis('off'); ax.set_title('a   B1 · Pratt bridge with crossed diagonals · 61 members',loc='left',fontsize=7.8)
ax.legend(handles=H_mem+[Line2D([],[],color=PINK,lw=1.1,marker='v',ms=4,label='deck load')],loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=4,fontsize=6.8,handlelength=2.0)
# R1 plan
n='R1'; T=C.STRUCT[n](); X=T.nodes
ax=fig.add_subplot(gs[1,0]); top=X[:,2]>0.1
for e,(a_,b_) in enumerate(T.el):
    p,q=X[a_],X[b_]
    if top[a_] and top[b_]: ax.plot([p[0],q[0]],[p[1],q[1]],color=INK,lw=1.1,zorder=3)
    elif not top[a_] and not top[b_]: ax.plot([p[0],q[0]],[p[1],q[1]],color=PINK,lw=1.1,ls=(0,(3,2)),zorder=2)
    else: ax.plot([p[0],q[0]],[p[1],q[1]],color=LIGHT,lw=0.7,zorder=1)
sup=sorted(set(k//3 for k in T.fixed)); ax.plot(X[sup,0],X[sup,1],'s',color=INK,ms=3.2,zorder=4)
ldn=np.where(np.abs(T.F[2::3])>0)[0]; ax.plot(X[ldn,0],X[ldn,1],'o',mfc='w',mec=PINK,ms=3.0,mew=0.9,zorder=5)
ax.legend(handles=[Line2D([],[],color=INK,lw=1.1,label='top layer'),Line2D([],[],color=PINK,lw=1.1,ls=(0,(3,2)),label='bottom layer'),
    Line2D([],[],color=LIGHT,lw=0.9,label='diagonals'),Line2D([],[],ls='',marker='s',color=INK,ms=3.2,label='support'),
    Line2D([],[],ls='',marker='o',mfc='w',mec=PINK,ms=3.2,label='vertical load')],loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=2,fontsize=6.6,handlelength=1.8)
ax.set_aspect('equal'); ax.axis('off'); ax.set_title('b   R1 · space grid roof, plan · 288 members',loc='left',fontsize=7.8)
# F1
n='F1'; T=C.STRUCT[n](); X=T.nodes; A=np.array(S[n]['A']); f0=T.forces(A); r0=np.abs(f0)/A
ax=fig.add_subplot(gs[1,1]); member_lines(ax,T,X,f0,r0)
for x in sorted(set(k//2 for k in T.fixed)): pin(ax,X[x,0],X[x,1],s=0.22)
ldn=np.where(np.abs(T.F[1::2])>0)[0]
for k in ldn: ax.annotate('',xy=(X[k,0],X[k,1]+0.04),xytext=(X[k,0],X[k,1]+0.42),arrowprops=dict(arrowstyle='-|>',color=PINK,lw=0.8,mutation_scale=6),zorder=6)
lt=np.where(np.abs(T.F[0::2])>0)[0]
for k in lt: ax.annotate('',xy=(X[k,0]-0.04,X[k,1]),xytext=(X[k,0]-0.55,X[k,1]),arrowprops=dict(arrowstyle='-|>',color=INK,lw=0.8,mutation_scale=6),zorder=6)
ax.legend(handles=H_mem[:2]+[Line2D([],[],color=PINK,lw=0.9,marker='v',ms=3.5,label='gravity load'),Line2D([],[],color=INK,lw=0.9,marker='>',ms=3.5,label='lateral load (15%)')],
          loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=2,fontsize=6.6,handlelength=1.8)
ax.set_aspect('equal'); ax.axis('off'); ax.set_title('c   F1 · braced frame, 6 storeys · 78 members',loc='left',fontsize=7.8)
# results: grouped bars
ax=fig.add_subplot(gs[2,:]); ks=['none','self','1hop','2hop','central','2hop_brain']; labs=['no control','self-only','1-hop','2-hop','centralised','2-hop + brain']; w=0.13
for gi,n in enumerate(['B1','R1','F1']):
    cs=[c for c in S[n]['cases'] if 'tcr' in c]
    for i,k in enumerate(ks):
        v=np.mean([c['tcr'][k][0] for c in cs]); x=gi+(i-2.5)*w
        ax.bar(x,v,w,color=BAR[k],ec=INK,lw=0.5,label=labs[i] if gi==0 else None)
        inside=v>120; dark=k in ('2hop','central','2hop_brain','1hop')
        ax.text(x,v-10 if inside else v+8,f'{v:.0f}',ha='center',va='top' if inside else 'bottom',fontsize=5.8,color=('white' if dark else INK) if inside else MUTED,rotation=90)
    idl=[c['ideal_tcr'] for c in cs if c.get('ideal_tcr') is not None]
    if idl: ax.plot([gi-0.45,gi+0.45],[np.mean(idl)]*2,color=PINK,ls=(0,(2,1.5)),lw=1.5,label='ideal (LP)' if gi==1 else None)
    else: ax.text(gi,120,'every case collapses\nat the impact\nunder every controller',ha='center',fontsize=6.4,color=MUTED)
ax.set_xticks(range(3)); ax.set_xticklabels([f'{n}  ({len([c for c in S[n]["cases"] if "tcr" in c])} cases)' for n in ['B1','R1','F1']],fontsize=7.5)
ax.set_ylim(0,760); ax.set_ylabel('mean critical\ntemperature (°C)',fontsize=7.5); ax.grid(axis='x',visible=False); ax.set_xlim(-0.55,2.55)
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.13),ncol=7,fontsize=6.4,handlelength=1.4,columnspacing=0.9)
ax.text(-0.09,1.04,'d',transform=ax.transAxes,fontsize=10,fontweight='bold')
save(fig,'figMH_h')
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
