"""Figures of the time-domain fire analysis and the paired comparison (revision)."""
import json, numpy as np
from webstyle import *
from pathlib import Path; import mh_time as MT
from matplotlib.patches import Patch
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
D={n:json.load(open(root/f'data/mht_{n}.json')) for n in ['T1','T2','T3','B1','R1','F1'] if (root/f'data/mht_{n}.json').exists()}
fig=plt.figure(figsize=(6.9,7.0)); gs=fig.add_gridspec(2,2,height_ratios=[1,1.1],hspace=0.72,wspace=0.32)
# (a) temperatures
ax=fig.add_subplot(gs[0,0]); th=60; t=np.arange(0,240,1.0); g=[MT.gas(x,th) for x in t]
ax.plot(t,g,color=INK,lw=1.3,label='gas, ISO 834 + cooling');
for AmV,ls,lab in ((177,'-','protected, thin ($A_m/V$=177 m$^{-1}$)'),(89,'--','protected, thick (89 m$^{-1}$)')):
    h=MT.steel_history(np.array([float(AmV)]),th,True,sample=1.0); ax.plot(np.arange(1,len(h)+1),h[:,0],color=PINK,ls=ls,lw=1.3,label=lab)
h=MT.steel_history(np.array([177.]),th,False,sample=1.0); ax.plot(np.arange(1,len(h)+1),h[:,0],color=MUTED,ls=':',lw=1.2,label='unprotected, thin')
ax.axvline(th,color=LIGHT,lw=0.8); ax.text(th+3,1040,'end of heating',fontsize=6.8,color=MUTED)
ax.set_xlim(0,240); ax.set_ylim(0,1100); ax.set_xlabel('time (min)'); ax.set_ylabel('temperature (°C)'); ax.legend(fontsize=6.4,loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=2,handlelength=1.8); label(ax,'a',-0.15,1.03)
# (b) mean fire resistance (pale bar) and damage-free resistance (solid part), protected, load ratio 0.6
ax=fig.add_subplot(gs[0,1]); ks=['none','self','2hop','central','2hop_brain','lp']; names=[n for n in ['T1','T2','T3','B1','R1','F1'] if n in D and 'prot_0.6' in D[n]]
out={}
for k in ks:
    v=[]; vf=[]
    for n in names:
        r=D[n]['prot_0.6'].get(k)
        v.append(np.nan if r is None else np.mean([q[0] for q in r])); vf.append(np.nan if r is None else np.mean([q[2] for q in r]))
    out[k]=dict(res=v,free=vf)
from matplotlib.colors import to_rgba
show=['none','self','2hop','central']; COL={'none':'#bdbdbb','self':'#8a8a88','2hop':INK,'central':PINK}; LABS={'none':'no control','self':'self-only','2hop':'2-hop','central':'centralised'}
w=0.2; x=np.arange(len(names))
for i,k in enumerate(show):
    xs=x+(i-1.5)*w; c=COL[k]
    ax.bar(xs,out[k]['res'],w*0.92,color=to_rgba(c,0.28),ec=c,lw=0.7)
    ax.bar(xs,out[k]['free'],w*0.92,color=c,ec=c,lw=0.7,label=LABS[k])
ax.set_xticks(x); ax.set_xticklabels(names)
if 'B1' in names: ax.text(names.index('B1'),6,'collapses\nat impact',ha='center',va='bottom',fontsize=5.8,color=MUTED)
ax.set_ylabel('mean time (min)'); ax.grid(axis='x',visible=False); ax.set_ylim(0,250)
iT3=names.index('T3') if 'T3' in names else None
if iT3 is not None:
    ncap=sum(q[3] is None for q in D['T3']['prot_0.6']['2hop']); ax.text(iT3+0.1,max(out['2hop']['res'][iT3],out['central']['res'][iT3])+6,f'{ncap} of {len(D["T3"]["prot_0.6"]["2hop"])} cases\nreach 240 min',ha='center',va='bottom',fontsize=5.8,color=MUTED)
from matplotlib.patches import Patch
h,l=ax.get_legend_handles_labels()
h+=[Patch(fc=to_rgba(INK,0.28),ec=INK,lw=0.7),Patch(fc=INK,ec=INK)]; l+=['pale: fire resistance','solid: damage-free']
ax.legend(h,l,fontsize=6.2,ncol=3,loc='upper center',bbox_to_anchor=(0.5,-0.13),columnspacing=1.0,handlelength=1.2); label(ax,'b',-0.15,1.03)
# (c) paired comparison of two-hop control with each alternative, all cases of all structures, protected 0.6
ax=fig.add_subplot(gs[1,:]); alts=['none','self','central','2hop_brain','lp']; rows=[]
for metric,idx in (('fire resistance',0),('damage-free resistance',2)):
    for a_ in alts:
        W=T_=L_=0
        for n in names:
            r2=D[n]['prot_0.6'].get('2hop'); ra=D[n]['prot_0.6'].get(a_)
            if r2 is None or ra is None: continue
            for p,q in zip(r2,ra):
                if p[idx]>q[idx]: W+=1
                elif p[idx]==q[idx]: T_+=1
                else: L_+=1
        rows.append((metric,a_,W,T_,L_))
yl=[]; gap=1.6
for i,(m,a_,W,T_,L_) in enumerate(rows):
    tot=W+T_+L_; y=i+(gap if m=='damage-free resistance' else 0)
    for left,val,fc,tc in ((0,W,PINK,'white'),(W,T_,'#e5e5e3',INK),(W+T_,L_,INK,'white')):
        if val==0: continue
        ax.barh(y,val/tot,left=left/tot,color=fc,ec=INK,lw=0.4,height=0.72)
        if val/tot>0.035: ax.text((left+val/2)/tot,y,str(val),ha='center',va='center',fontsize=6.6,color=tc)
        else: ax.text((left+val)/tot+0.006 if fc==PINK else left/tot-0.006,y,str(val),ha='left' if fc==PINK else 'right',va='center',fontsize=6.6,color=PINK if fc==PINK else INK)
    ax.text(1.01,y,f'of {tot}',va='center',fontsize=6.6,color=MUTED)
    yl.append((y,'vs '+('online LP' if a_=='lp' else STY[a_]['lab'])))
ax.set_yticks([y for y,_ in yl]); ax.set_yticklabels([s_ for _,s_ in yl],fontsize=7); ax.tick_params(axis='y',length=0); ax.invert_yaxis(); ax.set_xlim(0,1.09); ax.set_xticks([0,0.25,0.5,0.75,1.0]); ax.set_xticklabels(['0','25%','50%','75%','100%'])
ax.set_xlabel('share of the cases'); ax.grid(axis='y',visible=False)
ax.text(0,-0.95,'FIRE RESISTANCE: two-hop control against …',fontsize=6.8,color=PINK,family='DejaVu Sans Mono',ha='left',va='center')
ax.text(0,len(alts)+gap-0.95,'DAMAGE-FREE RESISTANCE: two-hop control against …',fontsize=6.8,color=PINK,family='DejaVu Sans Mono',ha='left',va='center')
ax.legend(handles=[Patch(fc=PINK,ec=INK,label='two-hop longer'),Patch(fc='#e5e5e3',ec=INK,label='equal'),Patch(fc=INK,ec=INK,label='two-hop shorter')],loc='upper center',ncol=3,fontsize=7,bbox_to_anchor=(0.45,-0.2))
label(ax,'c',-0.17,1.06)
save(fig,'figMH_n',P)
json.dump(dict(names=names,mean=out,paired=rows),open(root/'data/mht_summary.json','w'),indent=1,default=float)
for r in rows: print(r)
for k in ks: print(k,[None if np.isnan(v) else round(v) for v in out[k]['res']],[None if np.isnan(v) else round(v) for v in out[k]['free']])
