"""Figures of the multi-hazard manuscript in the style of the web model (ink, pink accent, light grids, Inter)."""
import json, numpy as np
from webstyle import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from pathlib import Path; from model import Truss, hop_mask; import multihazard as mh
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
SM=json.load(open(root/'data/mh_summary.json')); BD=json.load(open(root/'data/mh_bound.json')); TH=[150,200,250,300,350,400,450,500,550,600,650,700]
def box(ax,x,y,w,h,txt,fc='white',ec=INK,fs=8,bold=False,col=INK,lw=0.8):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='square,pad=0',fc=fc,ec=ec,lw=lw))
    ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,fontweight='bold' if bold else 'normal',color=col,linespacing=1.35)
def arr(ax,p,q,c=INK,cs='arc3'):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=11,lw=0.9,color=c,shrinkA=0,shrinkB=0,connectionstyle=cs))
mono=dict(family='DejaVu Sans Mono')
# ---- (METH) control loop with the equation numbers of this paper
fig=plt.figure(figsize=(6.8,3.2)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,17); ax.set_ylim(0,8.2); ax.axis('off')
for x,t in ((2.3,'01 / STRUCTURE'),(8.5,'02 / MEMBER k, EVERY STEP'),(14.6,'03 / BRAIN NODE')): ax.text(x,7.75,t,ha='center',fontsize=7.5,color=MUTED,**mono)
box(ax,0.2,2.5,4.2,3.9,'damaged, heated truss\n\n$\\mathbf{f}=\\mathbf{f}_d+\\mathbf{S}\\,(\\boldsymbol{\\delta}+\\boldsymbol{\\delta}_{th})$\nEq. (1)\n\nbest possible: LP, Eq. (5)',fc='#f7f7f5')
ys=[6.3,4.75,3.2,1.65]; tx=['read own force $f_k$','overload $e_k=\\max(0,\\,r_k-r^{*})$','hear $e_j$ from $j\\in\\mathcal{N}(k)$','update $\\delta_k$, Eq. (2)']
for n,(y,t) in enumerate(zip(ys,tx)):
    box(ax,6.0,y,5.0,1.05,t); ax.text(6.15,y+0.52,f'{n+1:02d}',fontsize=7,color=PINK,va='center',**mono)
for a_,b_ in zip(ys[:-1],ys[1:]): arr(ax,(8.5,a_),(8.5,b_+1.05))
arr(ax,(4.4,5.6),(6.0,6.8)); ax.text(4.55,6.55,'forces',fontsize=7.5,color=MUTED)
arr(ax,(6.0,2.15),(4.4,3.0)); ax.text(4.4,1.75,'actuate $\\delta_k$',fontsize=7.5,color=MUTED)
box(ax,12.9,4.1,3.6,2.0,'worst overload\n$e_{\\max}=\\max_j e_j$',fc=PINK_L,ec=PINK)
arr(ax,(11.0,5.27),(12.9,5.6),c=PINK); ax.text(11.0,6.15,'ascending $e_k$',fontsize=7.5,color=PINK)
arr(ax,(12.9,4.5),(11.0,3.75),c=PINK); ax.text(11.05,3.25,'descending $e_{\\max}$',fontsize=7.5,color=PINK)
ax.text(15.0,2.85,'weights $e_j\\,(e_j/e_{\\max})^{p-2}$\n$p=16$; without brain $p=2$',ha='center',va='top',fontsize=7.5)
ax.text(8.5,0.75,'self-only: $\\mathcal{N}(k)=\\{k\\}$ · one-hop and two-hop: joint neighbours · centralised: all members',ha='center',fontsize=7.5,color=MUTED)
save(fig,'figMETH_B',P)
# ---- (a) sequence
fig=plt.figure(figsize=(6.8,1.8)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,20); ax.set_ylim(0,4.3); ax.axis('off')
st=[('01','Impact','one member is lost'),('02','Control','360 steps, then\nfailure check'),('03','Fire','zone heated to $\\theta_{max}$\nin 8 increments'),('04','Cooling','back to 20 °C\nin 8 increments'),('05','Residual','capacity $\\lambda/\\lambda_0$,\nfailed members')]
x=0.2; W=3.6
for i,(n,t,s) in enumerate(st):
    hz=i in (0,2); box(ax,x,1.0,W,3.0,'',fc=PINK_L if hz else 'white',ec=PINK if hz else INK)
    ax.text(x+0.18,3.62,n,fontsize=7,color=PINK if hz else MUTED,**mono); ax.text(x+W/2,3.2,t,ha='center',fontsize=9,fontweight='bold')
    ax.text(x+W/2,2.0,s,ha='center',va='center',fontsize=7.8,linespacing=1.3)
    if i<4: arr(ax,(x+W,2.5),(x+W+0.4,2.5))
    x+=W+0.4
ax.text(10,0.4,'stages 03 and 04: each increment is followed by 120 control steps and a failure check',ha='center',fontsize=7.5,color=MUTED)
save(fig,'figMH_a',P)
# ---- (j) theory: what fire does to a member and what an actuator can undo
fig,axs=plt.subplots(1,4,figsize=(6.9,2.25),gridspec_kw=dict(width_ratios=[1,1,1,1.3],wspace=0.5))
def wall(ax,x): ax.add_patch(Rectangle((x-0.12,-0.6),0.12 if x<1 else 0.12,1.2,fc='#d9d9d7',ec=INK,lw=0.6,hatch='////'))
for k,ax in enumerate(axs[:3]):
    ax.set_xlim(-0.3,3.6); ax.set_ylim(-1.2,1.6); ax.axis('off'); ax.add_patch(Rectangle((-0.12,-0.6),0.12,1.2,fc='#d9d9d7',ec=INK,lw=0.6)); ax.add_patch(Rectangle((3.0,-0.6),0.12,1.2,fc='#d9d9d7',ec=INK,lw=0.6))
    if k==0:
        ax.add_patch(Rectangle((0,-0.12),2.6,0.24,fc=PINK_L,ec=PINK,lw=0.8)); ax.add_patch(Rectangle((2.6,-0.12),0.4,0.24,fc='white',ec=PINK,lw=0.8,ls='--'))
        ax.plot([2.6,3.0],[0.4,0.4],color=PINK,lw=0.9); ax.plot([2.6,2.6],[0.3,0.5],color=PINK,lw=0.9); ax.plot([3.0,3.0],[0.3,0.5],color=PINK,lw=0.9); ax.text(2.8,0.6,'$\\varepsilon_{th}L$',ha='center',fontsize=7.5,color=PINK)
        ax.text(1.5,1.25,'heated, free',ha='center',fontsize=8,fontweight='bold'); ax.text(1.5,-0.95,'wants to expand',ha='center',fontsize=7.5,color=MUTED)
    if k==1:
        ax.add_patch(Rectangle((0,-0.12),3.0,0.24,fc=PINK,ec=PINK,lw=0.8))
        for x1,x2 in ((0.9,0.15),(2.1,2.85)): ax.add_patch(FancyArrowPatch((x1,0.45),(x2,0.45),arrowstyle='-|>',mutation_scale=10,lw=1.0,color=INK))
        ax.text(1.5,0.78,'pushes on supports',ha='center',fontsize=6.8,color=MUTED)
        ax.text(1.5,1.25,'heated, restrained',ha='center',fontsize=8,fontweight='bold'); ax.text(1.5,-0.95,'$f=-k\\,\\varepsilon_{th}L$ (compression)',ha='center',fontsize=7.5,color=MUTED)
    if k==2:
        ax.add_patch(Rectangle((0,-0.12),2.2,0.24,fc=PINK_L,ec=PINK,lw=0.8)); ax.add_patch(Rectangle((2.2,-0.18),0.8,0.36,fc='white',ec=INK,lw=0.9))
        ax.text(2.6,0,'$\\delta$',ha='center',va='center',fontsize=8); ax.text(1.5,1.25,'actuator retracts',ha='center',fontsize=8,fontweight='bold')
        ax.text(1.5,-0.95,'$\\delta=-\\varepsilon_{th}L$',ha='center',fontsize=7.5,color=MUTED)
    label(ax,'abc'[k],0.0,0.95)
ax=axs[3]; t=np.linspace(20,750,200)
ax.plot(t,mh.ky(t),color=INK,lw=1.4,label='capacity $k_y(\\theta)$'); ax.axhline(0.8,color=PINK,lw=1.2,ls='--',label='demand (80% utilised)')
ax.fill_between(t,mh.ky(t),0.8,where=mh.ky(t)<0.8,color=PINK_L,lw=0); ax.annotate('must be\nrerouted',xy=(640,0.6),xytext=(250,0.5),fontsize=7,color=PINK,ha='center',arrowprops=dict(arrowstyle='-|>',color=PINK,lw=0.8))
ax.set_xlim(20,750); ax.set_ylim(0,1.1); ax.set_xlabel('member temperature (°C)'); ax.set_ylabel('force / capacity'); ax.legend(loc='lower left',fontsize=6.6)
label(ax,'d',0.0,1.02)
save(fig,'figMH_j',P)
# ---- (b) EN 1993-1-2 factors and the compressive capacity used (FE-calibrated)
t=np.linspace(20,800,300); fig,ax=plt.subplots(figsize=(2.9,2.2))   # drawn at its printed size (half the text width)
FEC=json.load(open(root/'data/fe_capacity.json'))['0.5']; tf=np.array([float(k) for k in FEC]); vf=np.array(list(FEC.values()))/FEC['20']
ax.plot(t,mh.ky(t),color=INK,lw=1.4,label='$k_y$'); ax.plot(t,mh.kE(t),color=MUTED,lw=1.2,ls='--',label='$k_E$')
ax.plot(t,mh.kc_en(t),color=MUTED,lw=1.0,ls=(0,(1,1.5)),label='$k_y\\chi_{fi}(\\theta)/\\chi_{fi}(20)$')
ax.plot(t,mh.kc(t),color=PINK,lw=1.6,label='$k_c$, used'); ax.plot(tf,vf,'o',ms=3,mfc='white',mec=PINK,mew=0.9,label='OpenSees member')
ax.set_xlabel('steel temperature (°C)'); ax.set_ylabel('reduction factor'); ax.set_ylim(0,1.12); ax.set_xlim(20,800)
a2=ax.twinx(); a2.spines['right'].set_visible(True); a2.grid(False); a2.plot(t,mh.eth(t),color=INK,lw=1,ls=':'); a2.set_ylabel('thermal strain / $\\varepsilon_y$'); a2.set_ylim(0,7.5)
a2.axhline(5,color=PINK,lw=0.7,ls=(0,(1,2))); a2.text(792,4.85,'actuator\nstroke',fontsize=6.6,color=PINK,ha='right',va='top',linespacing=1.1); a2.text(705,5.55,'$\\varepsilon_{th}$',fontsize=8)
ax.legend(loc='upper center',fontsize=6.8,handlelength=1.8,bbox_to_anchor=(0.5,-0.24),ncol=2,columnspacing=0.8)
save(fig,'figMH_b',P)
# ---- (c) survival
fig,axs=plt.subplots(1,3,figsize=(6.8,2.3),sharey=True)
for i,(ax,n) in enumerate(zip(axs,['T1','T2','T3'])):
    S=SM[n]
    for k in ['none','self','1hop','2hop','2hop_brain']:
        s_=STY[k]; ax.plot(TH,[S[k]['survival'][str(th)] for th in TH],color=s_['c'],ls=s_['ls'],marker=s_['m'],ms=3.8,lw=1.3 if k in ('2hop','2hop_brain') else 1.0,label=s_['lab'])
    idl=[np.mean([(lambda v: v is not None and v<=1.0)(r['t'][f'full_{th}']) for r in BD[n]]) for th in TH]
    ax.plot(TH,idl,color=PINK,ls=(0,(2,1.5)),lw=1.5,label=STY['ideal']['lab'])
    ax.set_title(f"{n} · {S['nrec']} cases",fontsize=8,color=MUTED,**mono); ax.set_xlabel('fire temperature (°C)'); ax.set_xticks([200,300,400,500,600,700]); ax.set_ylim(-0.04,1.06)
axs[0].set_ylabel('fraction surviving')
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=6,bbox_to_anchor=(0.5,-0.2),fontsize=7.2,handlelength=2.4)
save(fig,'figMH_c',P)
# ---- (d) mean critical temperature
MPB={n:(lambda d: d.get('base',d.get('radius=1.5')))(json.load(open(root/f'data/mhp_{n}.json'))) for n in ['T1','T2','T3']}
fig,ax=plt.subplots(figsize=(6.6,2.3)); pol=['none','self','1hop','2hop','central','2hop_brain']; x=np.arange(3); w=0.12
for i,k in enumerate(pol):
    v=[float(np.mean([y[0] for y in MPB[n][k]])) for n in ['T1','T2','T3']]
    ax.bar(x+(i-3)*w,v,w,color=BAR[k],ec=INK,lw=0.5,label=STY[k]['lab'])
for j,n in enumerate(['T1','T2','T3']): ax.plot([j-0.38,j+0.38],[SM[n]['ideal_tcr_mean']]*2,color=PINK,ls=(0,(2,1.5)),lw=1.6,label=STY['ideal']['lab'] if j==0 else None)
ax.set_xticks(x); ax.set_xticklabels(['T1','T2','T3']); ax.set_ylabel('mean critical\ntemperature (°C)'); ax.set_ylim(0,640); ax.grid(axis='x',visible=False)
ax.legend(ncol=7,loc='lower center',bbox_to_anchor=(0.5,-0.36),fontsize=7.2,handlelength=1.4,columnspacing=0.9)
save(fig,'figMH_d',P)
# ---- (e) one sequence in time
D3=json.load(open(root/'data/mh_T3.json')); c=[c for c in D3['cases'] if c['removed']==17][0]; th=500
fig,(a0,a1)=plt.subplots(2,1,figsize=(6.6,3.3),sharex=True,gridspec_kw=dict(height_ratios=[1,2.2],hspace=0.12))
nI=36; nF=8*12; tt=np.arange(nI+2*nF)*10; temp=np.r_[np.full(nI,20.),np.repeat(np.linspace(20,th,9)[1:],12),np.repeat(np.linspace(th,20,9)[1:],12)]
a0.fill_between(tt,20,temp,step='post',color=PINK_L,lw=0); a0.step(tt,temp,color=PINK,lw=1.1,where='post'); a0.set_ylabel('zone\ntemp. (°C)'); a0.set_ylim(0,560); a0.set_yticks([20,250,500])
for k in ['none','self','2hop','2hop_brain']:
    o=c[f'{k}_{th}']; tr=np.array(o['trace']); s_=STY[k]; x_=np.arange(len(tr))*10
    a1.plot(x_,tr,color=s_['c'],ls=s_['ls'],lw=1.5 if k=='2hop' else 1.0,label=s_['lab']+(' · collapses' if o['collapse'] else ' · survives'),zorder=3 if k=='2hop' else 2)
    if o['collapse']: a1.plot(x_[-1],min(tr[-1],1.75),marker='X',ms=8,color=s_['c'],mec='w',zorder=5)
for a in (a0,a1):
    for xv in (nI*10,(nI+nF)*10): a.axvline(xv,color=LIGHT,lw=0.8,zorder=0)
a1.axhline(1.0,color=PINK,lw=0.8,ls=':'); a1.set_ylim(0.85,1.8); a1.set_ylabel('peak stress ratio'); a1.set_xlabel('control step')
for xx,tt_ in ((nI*5,'IMPACT'),((nI+nF/2)*10,'HEATING'),((nI+1.5*nF)*10,'COOLING')): a1.text(xx,1.72,tt_,ha='center',fontsize=7,color=MUTED,**mono)
a1.plot([],[],ls='',marker='X',ms=7,color=MUTED,mec='w',label='collapse'); a1.legend(loc='upper center',bbox_to_anchor=(0.5,-0.25),ncol=3,fontsize=7.3)
save(fig,'figMH_e',P)
# ---- (k) cascade and stress states, T2 member 103, 450 C
r2=mh.R['T2']; T=Truss(tuple(r2['shape']),r2['load_nodes']); A=np.array(r2['A']); FS=mh.Fast(T); f0,u,_,_=FS.solve(A/T.L,np.zeros(T.M)); u0=np.abs(u).max()
X=T.nodes; mid=(X[T.el[:,0]]+X[T.el[:,1]])/2; e0=103; zone=np.where(np.linalg.norm(mid-mid[e0],axis=1)<=1.5)[0]; zone=zone[zone!=e0]
sup=[n for n in range(T.N) if X[n,0]==0]; ld=r2['load_nodes']
sn0=[]; o0=mh.simulate(T,FS,A,e0,zone,450,None,2,u0,snaps=sn0); sn2=[]; o2=mh.simulate(T,FS,A,e0,zone,450,hop_mask(T.NB,2),2,u0,snaps=sn2)
fig,axs=plt.subplots(3,1,figsize=(6.8,6.9)); plt.subplots_adjust(hspace=0.32,bottom=0.1)
cmap=matplotlib.colors.LinearSegmentedColormap.from_list('w',[INK,PINK]); fT=np.array(o0['fail_T'])
fcol={e:(INK if t<=20 else cmap((t-20)/430)) for e,t in zip(o0['failed'],fT)}
s=sn0[-1]; truss(axs[0],X,T.el,r=s['r'],f=s['f'],removed=e0,failed=o0['failed'],zone=zone,supports=sup,loads=ld,fcol=fcol)
axs[0].set_title(f"(a) no control · {sum(fT<=20)} fail at the impact"+(f", {sum(fT>20)} in the fire" if sum(fT>20) else " and leave a mechanism: collapse"),loc='left',fontsize=8)
s=[q for q in sn2 if q['stage']=='fire'][0]; truss(axs[1],X,T.el,r=s['r'],f=s['f'],act=s['dc'],removed=e0,zone=zone,supports=sup,loads=ld)
axs[1].set_title(f"(b) two-hop control at 450 °C · peak ratio {s['r'].max():.2f}, no failure",loc='left',fontsize=8)
s=sn2[-1]; truss(axs[2],X,T.el,r=s['r'],f=s['f'],act=s['dc'],removed=e0,supports=sup,loads=ld)
axs[2].set_title(f"(c) two-hop control after cooling · peak ratio {s['r'].max():.2f}, residual capacity {o2['lam']/1.25:.2f} of intact",loc='left',fontsize=8)
for ax in axs: ax.set_xlim(-0.5,12.5); ax.set_ylim(-0.6,4.3)
from matplotlib.lines import Line2D
H=[Line2D([],[],color=MID,lw=1.6,label='tension'),Line2D([],[],color=MID,lw=1.6,ls=(0,(3,2)),label='compression'),Line2D([],[],color=PINK,lw=2.2,label='over the limit'),
   Line2D([],[],color=PINK_L,lw=6,label='heated zone'),Line2D([],[],ls='',marker='o',mfc='w',mec=INK,ms=4,label='actuated member'),
   Line2D([],[],color=INK,lw=2.6,marker='o',mfc='w',ms=4,label='failed at impact'),Line2D([],[],color=PINK,lw=2.6,marker='o',mfc='w',ms=4,label='failed in fire'),
   Line2D([],[],ls='',marker='x',color=INK,ms=6,mew=2,label='removed member')]
fig.legend(handles=H,loc='lower center',ncol=4,bbox_to_anchor=(0.5,0.02),fontsize=7,handlelength=2.2)
save(fig,'figMH_k',P)
json.dump(dict(none_failed=len(o0['failed']),none_impact=int(sum(fT<=20)),hop2_peak_fire=float([q for q in sn2 if q['stage']=='fire'][0]['r'].max()),hop2_peak_cooled=float(sn2[-1]['r'].max()),hop2_lam=o2['lam']/1.25,hop2_failed=len(o2['failed'])),open(root/'data/figMH_k.json','w'))
# ---- (l) distribution of critical temperatures over all cases and repair demand
C={n:json.load(open(root/f'data/mhc_{n}.json')) for n in ['B1','R1','F1']}
rows=[]
for n in ['T1','T2','T3']: rows.append((n,{k:[y[0] for y in MPB[n][k]] for k in ['none','self','2hop']}))
for n in ['B1','R1','F1']:
    cs=[c for c in C[n]['cases'] if 'tcr' in c]; rows.append((n,{k:[c['tcr'][k][0] for c in cs] for k in ['none','self','2hop']}))
fig,(ax,bx)=plt.subplots(1,2,figsize=(6.9,3.3),gridspec_kw=dict(width_ratios=[1.75,1],wspace=0.32))
MK={'none':dict(marker='o',fc='white',ec='#8a8a8a',lab='no control'),'self':dict(marker='v',fc='#bdbdbb',ec=MID,lab='self-only'),'2hop':dict(marker='o',fc=INK,ec=INK,lab='2-hop')}
MC={'none':'#8a8a8a','self':MID,'2hop':PINK}; YC=20   # collapsed cases: critical temperature 20 C by definition
ax.axhspan(-10,62,color='#f3f3f1',zorder=0)
for i,(n,d) in enumerate(rows):
    for j,k in enumerate(['none','self','2hop']):
        v=np.array(d[k],float); x0=i+(j-1)*0.28; yv=np.where(v<=20,YC,v)
        for val in np.unique(yv):
            idx=np.where(yv==val)[0]; m=len(idx); per=4; rr=np.arange(m)//per; cc=np.arange(m)%per; nrow=np.minimum(per,m-rr*per)
            off=(cc-(nrow-1)/2)*0.05; yy=val+rr*(16 if val<=20 else -9)
            ax.scatter(x0+off,yy,s=13,marker=MK[k]['marker'],facecolors=MK[k]['fc'],edgecolors=MK[k]['ec'],linewidths=0.7,zorder=3,label=MK[k]['lab'] if (i==0 and val==np.unique(yv)[0]) else None)
        ax.plot([x0-0.12,x0+0.12],[v.mean()]*2,color=MC[k],lw=2.2,zorder=4,solid_capstyle='butt')
ax.set_xticks(range(6)); ax.set_xticklabels([r[0] for r in rows]); ax.set_ylabel('critical temperature (°C)'); ax.set_ylim(-10,620); ax.set_yticks([20,100,200,300,400,500,600]); ax.set_yticklabels(['collapse','100','200','300','400','500','600']); ax.grid(axis='x',visible=False)
ax.set_xlim(-0.5,5.5)
for x_ in np.arange(0.5,5.5,1): ax.axvline(x_,color=GRID,lw=0.8,zorder=0)
h,l=ax.get_legend_handles_labels()
from matplotlib.lines import Line2D
h+= [Line2D([],[],color='#8a8a8a',lw=2.2),Line2D([],[],color=MID,lw=2.2),Line2D([],[],color=PINK,lw=2.2)]; l+=['mean, no control','mean, self-only','mean, 2-hop']
ax.legend(h,l,loc='upper center',ncol=3,fontsize=6.4,bbox_to_anchor=(0.5,-0.1),handlelength=1.6,columnspacing=1.0)
label(ax,'a',-0.12,1.03)
L={n:json.load(open(root/f'data/mhp_{n}.json')) for n in ['T1','T2']}
for j,k in enumerate(['none','self','2hop']):
    v=[np.mean([y[1] for n in L for y in L[n][f'load={lr}'][k] if y[1] is not None]) for lr in (0.5,0.7,1.0)]
    xs=np.arange(3)+(j-1)*0.27
    bx.bar(xs,v,0.27,color=BAR[k] if k!='2hop' else PINK,ec=INK,lw=0.5,label=STY[k]['lab'])
    for x_,y_ in zip(xs,v): bx.text(x_,y_+0.3,f'{y_:.1f}' if y_>0 else '0',ha='center',va='bottom',fontsize=6.4,color=PINK if k=='2hop' else MUTED)
bx.set_xticks(range(3)); bx.set_xticklabels(['0.5','0.7','1.0']); bx.set_xlabel('load ratio in the fire'); bx.set_ylabel('failed members at the\ncritical temperature'); bx.grid(axis='x',visible=False)
bx.set_ylim(0,16); bx.set_yticks([0,5,10,15]); bx.legend(fontsize=6.6,loc='upper center',bbox_to_anchor=(0.5,-0.25),ncol=3,handlelength=1.4,columnspacing=0.8); label(bx,'b',-0.2,1.03)
save(fig,'figMH_l',P)
print('web-style figures ok')
