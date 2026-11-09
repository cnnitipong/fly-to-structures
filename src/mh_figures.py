"""Figures of the multi-hazard study (impact -> fire -> cooling with cascading failure)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from pathlib import Path; from model import Truss, hop_mask; import multihazard as mh
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'font.family':'serif','mathtext.fontset':'dejavuserif','axes.spines.top':False,'axes.spines.right':False})
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'; SM=json.load(open(root/'data/mh_summary.json')); BD=json.load(open(root/'data/mh_bound.json'))
TH=[150,200,250,300,350,400,450,500,550,600,650,700]
STY={'none':dict(c='0.65',ls=':',m='x',lab='no control'),'self':dict(c='0.55',ls='--',m='v',lab='self-only'),'1hop':dict(c='0.35',ls='-.',m='s',lab='1-hop'),
     '2hop':dict(c='0.0',ls='-',m='o',lab='2-hop'),'central':dict(c='0.2',ls=(0,(1,1)),m='d',lab='centralised'),'2hop_brain':dict(c='0.45',ls='-.',m='^',lab='2-hop + brain, $p$=16'),
     'ideal':dict(c='0.0',ls=(0,(5,2)),m='',lab='ideal (LP)')}
def save(fig,name):
    for ext,kw in (('pdf',{}),('png',{'dpi':220})): fig.savefig(P/f'{name}.{ext}',bbox_inches='tight',**kw)
    plt.close(fig)
# (1) hazard sequence schematic
fig=plt.figure(figsize=(6.8,1.75)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,20); ax.set_ylim(0.1,4.2); ax.axis('off')
stages=[('1 Impact','one member\nis lost'),('2 Control','360 steps, then\nfailure check'),('3 Fire','zone heated to $\\theta_{max}$\nin 8 increments'),('4 Cooling','back to 20 °C\nin 8 increments'),('5 Residual','capacity $\\lambda/\\lambda_0$,\nfailed members')]
x=0.2; W=3.6
for i,(t,s) in enumerate(stages):
    ax.add_patch(FancyBboxPatch((x,1.0),W,3.0,boxstyle='square,pad=0',fc='0.93' if i in (0,2) else 'white',ec='k',lw=0.8))
    ax.text(x+W/2,3.45,t,ha='center',va='center',fontsize=8.5,fontweight='bold'); ax.text(x+W/2,2.15,s,ha='center',va='center',fontsize=8,linespacing=1.3)
    if i<4: ax.add_patch(FancyArrowPatch((x+W,2.5),(x+W+0.4,2.5),arrowstyle='-|>',mutation_scale=11,lw=0.9,color='k',shrinkA=0,shrinkB=0))
    x+=W+0.4
ax.text(10,0.45,'in stages 3 and 4 each increment is followed by 120 control steps and a failure check',ha='center',fontsize=8,style='italic')
save(fig,'figMH_a')
# (2) EN 1993-1-2 factors
t=np.linspace(20,800,300); fig,ax=plt.subplots(figsize=(3.2,2.4))
ax.plot(t,mh.ky(t),'k-',lw=1.3); ax.plot(t,mh.kE(t),'k--',lw=1.1); ax.plot(t,mh.kc(t),color='0.5',lw=1.3)
ax.text(330,1.03,'$k_y$',fontsize=8); ax.text(250,0.73,'$k_E$',fontsize=8); ax.text(405,0.84,'$k_c$',fontsize=8,color='0.4')
ax.set_xlabel('steel temperature (°C)'); ax.set_ylabel('reduction factor'); ax.set_ylim(0,1.12); ax.set_xlim(20,800)
a2=ax.twinx(); a2.spines['right'].set_visible(True); a2.plot(t,mh.eth(t),color='0.3',lw=1,ls=':'); a2.set_ylabel(r'thermal strain / $\varepsilon_y$',fontsize=8); a2.set_ylim(0,7.5)
a2.text(640,4.0,r'$\varepsilon_{th}$',fontsize=8,color='0.3')
for th in (400,700): ax.axvline(th,color='0.85',lw=0.6,zorder=0)
save(fig,'figMH_b')
# (3) survival vs fire temperature, recoverable cases
fig,axs=plt.subplots(1,3,figsize=(6.8,2.3),sharey=True)
for ax,n in zip(axs,['T1','T2','T3']):
    S=SM[n]
    for k in ['none','self','1hop','2hop','2hop_brain']:
        st=STY[k]; ax.plot(TH,[S[k]['survival'][str(th)] for th in TH],color=st['c'],ls=st['ls'],marker=st['m'],ms=4,lw=1.1,label=st['lab'])
    idl=[np.mean([ (lambda v: v is not None and v<=1.0)(r['t'][f'full_{th}']) for r in BD[n]]) for th in TH]
    ax.plot(TH,idl,color='k',ls=(0,(5,2)),lw=1.4,label='ideal (LP)')
    ax.set_title(f"{n} ({S['nrec']} cases)",fontsize=8.5); ax.set_xlabel('fire temperature (°C)'); ax.set_xticks([400,500,600,700]); ax.set_ylim(-0.04,1.04)
axs[0].set_ylabel('fraction surviving')
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=6,frameon=False,bbox_to_anchor=(0.5,-0.2),fontsize=7.5,handlelength=2.6)
save(fig,'figMH_c')
# (4) critical temperature by policy and ideal (extended grid from 300 C, mh_param base runs)
MPB={}
for n in ['T1','T2','T3']:
    d=json.load(open(root/f'data/mhp_{n}.json')); MPB[n]=d.get('base',d.get('radius=1.5'))
fig,ax=plt.subplots(figsize=(6.6,2.3)); pol=['none','self','1hop','2hop','central','2hop_brain']; x=np.arange(3); w=0.12
for i,k in enumerate(pol+['ideal']):
    v=[SM[n]['ideal_tcr_mean'] if k=='ideal' else float(np.mean([x[0] for x in MPB[n][k]])) for n in ['T1','T2','T3']]
    fc={'none':'white','self':'0.85','1hop':'0.65','2hop':'0.35','central':'0.5','2hop_brain':'0.15','ideal':'white'}[k]
    b=ax.bar(x+(i-3)*w,v,w,color=fc,ec='k',lw=0.6,hatch='////' if k=='ideal' else None,label=STY[k]['lab'])
ax.set_xticks(x); ax.set_xticklabels(['T1','T2','T3']); ax.set_ylabel('mean critical\ntemperature (°C)'); ax.set_ylim(0,620)
ax.legend(ncol=7,frameon=False,loc='lower center',bbox_to_anchor=(0.5,-0.36),fontsize=7.3,handlelength=1.4,columnspacing=0.9)
save(fig,'figMH_d')
# (5) example time history: T3, removed member 17, 500 C
D3=json.load(open(root/'data/mh_T3.json')); c=[c for c in D3['cases'] if c['removed']==17][0]; th=500
fig,(a0,a1)=plt.subplots(2,1,figsize=(6.6,3.3),sharex=True,gridspec_kw=dict(height_ratios=[1,2.2],hspace=0.12))
nI=36; nF=8*12; tt=np.arange(nI+2*nF)*10
temp=np.r_[np.full(nI,20.),np.repeat(np.linspace(20,th,9)[1:],12),np.repeat(np.linspace(th,20,9)[1:],12)]
a0.step(tt,temp,'k',lw=1,where='post'); a0.set_ylabel('zone\ntemp. (°C)'); a0.set_ylim(0,560); a0.set_yticks([20,250,500])
for k in ['none','self','2hop','2hop_brain']:
    o=c[f'{k}_{th}']; tr=np.array(o['trace']); st=STY[k]; x_=np.arange(len(tr))*10
    a1.plot(x_,tr,color=st['c'],ls=st['ls'],lw=1.0 if k!='2hop' else 1.3,label=st['lab']+(' (collapses)' if o['collapse'] else ' (survives)'),zorder=3 if k=='2hop' else 2)
    if o['collapse']:
        a1.plot(x_[-1],min(tr[-1],1.75),marker='X',ms=8,color='k',mec='w',zorder=5)
for a in (a0,a1):
    for xv in (nI*10,(nI+nF)*10): a.axvline(xv,color='0.75',lw=0.7,zorder=0)
a1.axhline(1.0,color='0.4',lw=0.7,ls=':'); a1.set_ylim(0.85,1.8); a1.set_ylabel('peak stress ratio'); a1.set_xlabel('control step')
a1.text(nI*5,1.72,'impact',ha='center',fontsize=7.5); a1.text((nI+nF/2)*10,1.72,'heating',ha='center',fontsize=7.5); a1.text((nI+1.5*nF)*10,1.72,'cooling',ha='center',fontsize=7.5)
a1.legend(frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.25),ncol=2,fontsize=7.5)
save(fig,'figMH_e')
# (6) failure maps, T2 removed 103, 450 C
D2=json.load(open(root/'data/mh_T2.json')); r2=mh.R['T2']; T=Truss(tuple(r2['shape']),r2['load_nodes']); X=T.nodes
c=[c for c in D2['cases'] if c['removed']==103][0]; th=450; A=np.array(r2['A'])
fig,axs=plt.subplots(2,1,figsize=(6.6,3.4))
for ax,k,lab in zip(axs,['none','2hop'],['(a) no control','(b) two-hop control']):
    o=c[f'{k}_{th}']; failed=set(o['failed']); zone=set(c['zone'])
    for e,(i,j) in enumerate(T.el):
        p,q=X[i],X[j]
        if e in zone: ax.plot(*zip(p,q),color='0.78',lw=5.5,solid_capstyle='round',zorder=1)
        if e==c['removed']: ax.plot(*zip(p,q),color='k',lw=0.8,ls=':',zorder=3); m=(p+q)/2; ax.plot(*m,'kx',ms=7,mew=2,zorder=4)
        elif e in failed: ax.plot(*zip(p,q),color='k',lw=2.4,zorder=3); m=(p+q)/2; ax.plot(*m,marker='o',ms=3.5,color='w',mec='k',mew=0.8,zorder=4)
        else: ax.plot(*zip(p,q),color='0.55',lw=0.5,zorder=2)
    ax.plot(np.zeros(5),np.arange(5),'k|',ms=9,mew=2.0)
    ln=r2['load_nodes']; ax.plot(X[ln,0],X[ln,1]-0.25,'kv',ms=5)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-0.5,12.6); ax.set_ylim(-0.6,4.3)
    ax.text(-0.5,4.6,lab+f": {len(failed)} member{'s' if len(failed)!=1 else ''} failed after the impact and the {th} °C fire",fontsize=8.5,fontweight='bold')
save(fig,'figMH_f')
print('figures ok')
