"""Reader-friendly versions of the key figures: direct labels, in-plot regime notes, an overview figure and the
generalisation figure. Runs last and overwrites the corresponding panels."""
import json, glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch; from pathlib import Path; from model import Truss, hop_mask
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'font.family':'serif'})
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'; R=json.load(open(root/'data/results.json'))
MM=json.load(open(root/'data/minimax2.json')); HS=json.load(open(root/'data/hop_sweep.json'))
def save(fig,name,extra=()):
    for ext,kw in (('pdf',{}),('png',{'dpi':200})): fig.savefig(P/f'{name}.{ext}',bbox_inches='tight',bbox_extra_artists=list(extra),**kw)
    plt.close(fig)
def lab(ax,x,y,t,**k): return ax.text(x,y,t,fontsize=7.5,va='center',bbox=dict(fc='white',ec='none',pad=0.4),**k)
case=R['T2']['cases'][1]; mm=[r for r in MM['T2'] if r['removed']==33][0]
# ================= Overview (a) truss after loss
r2=R['T2']; T=Truss(tuple(r2['shape']),r2['load_nodes']); A=np.array(r2['A']); X=T.nodes; el=T.el
Ad=A.copy(); Ad[33]*=1e-3; fd=T.forces(Ad); rr=np.abs(fd)/Ad; rr[33]=0
fig=plt.figure(figsize=(6.4,2.35)); ax=fig.add_axes([0,0,1,1]); arts=[]
for e,(i,j) in enumerate(el):
    if e==33: continue
    col='0.0' if rr[e]>1 else ('0.45' if rr[e]>0.5 else '0.8'); ax.plot(X[[i,j],0],X[[i,j],1],color=col,lw=0.4+1.8*min(rr[e],1.8),ls='-' if fd[e]>=0 else (0,(3,1.5)))
i,j=el[33]; ax.plot((X[i,0]+X[j,0])/2,(X[i,1]+X[j,1])/2,'kx',ms=9,mew=2)
ax.plot(X[r2['load_nodes'],0],X[r2['load_nodes'],1]-0.45,'kv',ms=8); ys=sorted(set(X[X[:,0]==0][:,1])); ax.plot([-0.3]*len(ys),ys,'k>',ms=5); ax.plot([-0.45,-0.45],[-0.2,4.2],'k-',lw=1.5)
ax.add_patch(FancyArrowPatch((4.6,5.15),(1.62,4.15),arrowstyle='-|>',mutation_scale=12,lw=0.8,color='k',connectionstyle='arc3,rad=0.15'))
arts.append(ax.text(4.75,5.15,'one member fails',fontsize=8,va='center'))
ax.add_patch(FancyArrowPatch((4.6,-1.05),(2.6,1.6),arrowstyle='-|>',mutation_scale=12,lw=0.8,color='k',connectionstyle='arc3,rad=-0.2'))
arts.append(ax.text(4.75,-1.05,'neighbours become overloaded (black, thick): peak stress ratio 1.65, limit 1.0',fontsize=8,va='center'))
arts.append(ax.text(12.75,-0.45,'load',fontsize=8,ha='left',va='center'))
ax.set_xlim(-1,13.5); ax.set_ylim(-1.5,5.6); ax.set_aspect('equal'); ax.axis('off'); save(fig,'figOV_a',arts)
# ================= Overview (b) who listens to whom
fig=plt.figure(figsize=(3.1,2.6)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,10); ax.set_ylim(0,8.6); ax.axis('off'); arts=[]
Tg=Truss((5,3),[]); Xg=Tg.nodes*1.7+np.array([1.4,1.0]); k=int(np.argmin([abs((Xg[a,0]+Xg[b,0])/2-4.8)+abs((Xg[a,1]+Xg[b,1])/2-2.7)+(0 if Xg[a,1]==Xg[b,1] else 9) for a,b in Tg.el]))
D1=Tg.NB[k]; D2=(Tg.NB[D1].any(0))&~D1; D2[k]=False
for e,(a,b) in enumerate(Tg.el):
    st=dict(color='0.85',lw=0.8)
    if D2[e]: st=dict(color='0.55',lw=1.4)
    if D1[e]: st=dict(color='0.15',lw=2.0)
    if e==k: st=dict(color='k',lw=3.4)
    ax.plot(Xg[[a,b],0],Xg[[a,b],1],solid_capstyle='round',**st)
mk=(Xg[Tg.el[k,0]]+Xg[Tg.el[k,1]])/2
ax.add_patch(Circle((5,7.7),0.45,fc='0.9',ec='k',lw=0.9)); arts.append(ax.text(5,7.7,'B',ha='center',va='center',fontsize=8))
ax.plot([5,mk[0]],[7.25,mk[1]+0.15],'k:',lw=0.9)
arts.append(ax.text(5.6,7.7,'brain node: receives every overload,\nbroadcasts the worst one',fontsize=7,va='center'))
for y,(c,lw,t) in zip([0.55,0.15],[('k',3.4,'member k'),('0.15',2.0,'1-hop: shares a joint with k')]): pass
items=[('k',3.4,'member k'),('0.15',2.0,'1-hop neighbours'),('0.55',1.4,'2-hop neighbours'),('0.85',0.8,'not heard by k')]
for n,(c,lw,t) in enumerate(items):
    yy=0.55-0.0; xx=0.4+n*2.45
for n,(c,lw,t) in enumerate(items):
    yy=0.35 if n<2 else -0.25; xx=0.3 if n%2==0 else 5.2
    ax.plot([xx,xx+0.8],[yy,yy],color=c,lw=lw); arts.append(ax.text(xx+1.0,yy,t,fontsize=7,va='center'))
ax.set_ylim(-0.6,8.6); save(fig,'figOV_b',arts)
# ================= Overview (c) outcome for the marginal case
names=['self-\nonly','1-hop','2-hop','all\nmem-\nbers','1-hop\n+brain','2-hop\n+brain']
vals=[case['self']['final'],case['1hop']['final'],case['2hop']['final'],case['central']['final'],mm['1hop_p16_s600'][0],mm['2hop_p16_s600'][0]]
fig,ax=plt.subplots(figsize=(3.1,2.6)); x=np.arange(6)
arts=[ax.text(5.5,1.53,'dashed: limit 1.0 (safe below)\ndotted: best possible (LP) %.2f'%case['lp'],ha='right',va='top',fontsize=7)]
ax.bar(x,vals,0.62,color=['white','0.75','0.45','0.2','0.6','0.3'],edgecolor='k',lw=0.6,zorder=2)
for xi,v in zip(x,vals): arts.append(ax.text(xi,v+0.012,f'{v:.2f}',ha='center',va='bottom',fontsize=7.5))
ax.axhline(1,color='k',lw=0.8,ls='--',zorder=3); ax.axhline(case['lp'],color='k',lw=0.8,ls=':',zorder=3)
ax.set_xticks(x,names,fontsize=7); ax.set_ylim(0.8,1.55); ax.set_xlim(-0.6,5.6); ax.set_ylabel('peak stress ratio after control')
save(fig,'figOV_c',arts)
# ================= Fig 2a convergence with direct labels
c=case; fig,ax=plt.subplots(figsize=(3.1,2.6)); arts=[]
sty={'self':('0.65',(0,(1,1)),'self-only'),'1hop':('0.5',(0,(4,2)),'1-hop'),'2hop':('0.25','-.','2-hop'),'central':('0.0','-','all members')}
ends={'self':1.44,'1hop':1.16,'2hop':1.03,'central':1.085}
for k_,(col,ls,nm) in sty.items():
    h=c[k_]['hist']; ax.plot(h,color=col,ls=ls,lw=1.4); arts.append(lab(ax,605,ends[k_],nm,ha='left'))
ax.axhline(1,color='k',lw=0.6,ls='--'); ax.axhline(c['lp'],color='k',lw=0.8,ls=':')
arts.append(lab(ax,300,0.955,f'best possible (LP) {c["lp"]:.2f}',ha='center')); arts.append(lab(ax,300,1.012,'limit 1.0',ha='center'))
ax.annotate('self-only control stalls',xy=(150,1.44),xytext=(170,1.62),fontsize=7.5,arrowprops=dict(arrowstyle='-|>',lw=0.6,mutation_scale=8,color='k'))
ax.set_xlim(0,600); ax.set_ylim(0.92,1.7); ax.set_xlabel('control step'); ax.set_ylabel('peak stress ratio (lower is better)'); save(fig,'fig02_a',arts)
# ================= Fig 2b per-case with regime bands
def percase(name,fname):
    cs=R[name]['cases']; idx=np.arange(len(cs)); fig,ax=plt.subplots(figsize=(3.1,2.7)); arts=[]
    for i_,cc in enumerate(cs):
        g='0.93' if cc['lp']<=0.9 else ('0.82' if cc['lp']<=1.0 else 'white'); ax.add_patch(Rectangle((i_-0.5,0),1,4,color=g,lw=0,zorder=0))
    MKr={'self':('s','0.6'),'1hop':('o','0.45'),'2hop':('^','0.2'),'central':('D','0.0')}
    for k_,(m,col) in MKr.items(): ax.plot(idx,[cc[k_]['final'] for cc in cs],ls='none',marker=m,mfc='white',mec=col,mew=1,ms=5,label=sty[k_][2],zorder=3)
    ax.plot(idx,[cc['lp'] for cc in cs],'k_',ms=13,mew=1.6,label='best possible (LP)',zorder=3); ax.axhline(1,color='k',lw=0.6,ls='--')
    ax.set_xticks(idx); ax.set_xlabel(f'damage case on {name}'); ax.set_ylabel('final peak stress ratio'); ax.set_ylim(0.6,2.9); ax.set_xlim(-0.5,len(cs)-0.5)
    lg=ax.legend(frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(0.5,1.0),fontsize=7,handletextpad=0.2,columnspacing=0.7)
    save(fig,fname,[lg]+arts)
percase('T2','fig02_b'); percase('T1','fig07_a')
# ================= Fig 10a regime map with regime labels
pts=[cc for n in ['T1','T2','T3'] for cc in R[n]['cases']]+[cc for n in ['T2','T3'] for cc in R[n]['severity']]
lp=np.array([cc['lp'] for cc in pts]); fig,ax=plt.subplots(figsize=(3.1,2.8)); arts=[]
ax.add_patch(Rectangle((0.6,0),0.3,4,color='0.94',lw=0,zorder=0)); ax.add_patch(Rectangle((0.9,0),0.1,4,color='0.82',lw=0,zorder=0))
MKr={'self':('s','0.6'),'1hop':('o','0.45'),'2hop':('^','0.2'),'central':('D','0.0')}
for k_,(m,col) in MKr.items(): ax.plot(lp,[cc[k_]['final'] for cc in pts],ls='none',marker=m,mfc='white',mec=col,mew=1,ms=4.5,label=sty[k_][2],zorder=3)
ax.plot([0.6,2.7],[0.6,2.7],'k:',lw=0.8); ax.axhline(1,color='k',lw=0.6,ls='--')
arts+= [ax.text(0.75,2.35,'recoverable',ha='center',va='center',fontsize=7,rotation=90),ax.text(0.95,2.35,'marginal',ha='center',va='center',fontsize=7,rotation=90),ax.text(1.85,2.65,'beyond repair',ha='center',va='center',fontsize=7)]
arts.append(lab(ax,2.65,0.75,'dotted line = best possible',ha='right'))
ax.set_xlim(0.6,2.7); ax.set_ylim(0.6,2.8); ax.set_xlabel('best possible peak ratio (LP optimum)'); ax.set_ylabel('final peak stress ratio')
lg=ax.legend(frameon=False,loc='lower right',fontsize=7,handletextpad=0.2); save(fig,'fig10_a',[lg]+arts)
# ================= Fig 11a hop sweep with note
hops=['0','1','2','3','4','5','central']; xs=np.arange(7); fig,ax=plt.subplots(figsize=(3.1,2.6)); g=[]
for n,ls in [('T1','--'),('T2','-')]:
    for cc in HS[n]['cases']:
        gg=[cc[h]['final']-cc['central']['final'] for h in hops]; g.append(gg); ax.plot(xs,gg,ls=ls,color='0.7',lw=0.8)
g=np.array(g); ax.plot(xs,g.mean(0),'k-',lw=2.2,marker='o',ms=4); ax.axhline(0,color='k',lw=0.6)
arts=[lab(ax,2.6,0.62,'thick line: average of the\n10 hard cases; thin: each case',ha='left'),lab(ax,3.0,0.24,'no further gain\nbeyond 2 hops',ha='left')]
ax.annotate('',xy=(2.1,0.02),xytext=(3.0,0.18),arrowprops=dict(arrowstyle='-|>',lw=0.6,mutation_scale=8,color='k'))
ax.set_xticks(xs,['0','1','2','3','4','5','all']); ax.set_xlabel('how far each member listens (hops)'); ax.set_ylabel('extra peak ratio vs listening to all'); ax.set_ylim(-0.1,1.0)
save(fig,'fig11_a',arts)
# ================= Fig 13 reweighting with direct labels
sel=[('T1',1),('T1',14),('T1',27),('T2',16),('T2',33),('T2',50)]; rows=[r for n in MM for r in MM[n] if (n,r['removed']) in sel]
fig,ax=plt.subplots(figsize=(3.1,2.6)); x=np.arange(3); w=0.26; arts=[]
for i_,(p,hat,lb) in enumerate([(2,'','p = 2: no brain'),(8,'//','p = 8'),(16,'xx','p = 16')]):
    v=[np.mean([r[f'{mk}_p{p}_s600'][0]-r['lp'] for r in rows]) for mk in ['1hop','2hop','central']]
    ax.bar(x+(i_-1)*w,v,w,color='white',edgecolor='k',hatch=hat,lw=0.6,label=lb)
    for xi,vi in zip(x+(i_-1)*w,v): arts.append(ax.text(xi,vi+0.006,f'{vi:.2f}',ha='center',va='bottom',fontsize=6.5))
ax.set_xticks(x,['1-hop','2-hop','all members']); ax.set_ylabel('distance from best possible'); ax.set_ylim(0,0.36)
lg=ax.legend(frameon=False,loc='upper right',fontsize=7); save(fig,'fig13_a',[lg]+arts)
# ================= Generalisation figure (other load cases)
G={}
for f in sorted(glob.glob(str(root/'data/gen_*.json'))):
    if 'counts' in f: continue
    nm=Path(f).stem[4:]; rows=json.load(open(f)); seen=set(); keep=[]
    for r in rows:
        key=round(r['lp'],6)
        if key in seen: continue
        seen.add(key); keep.append(r)
    G[nm]=keep
json.dump({k:len(v) for k,v in G.items()},open(root/'data/gen_counts.json','w'))
allr=[r for v in G.values() for r in v if 0.9<r['lp']<1.5]
fig,ax=plt.subplots(figsize=(3.1,2.6)); arts=[]; masks=['self','1hop','2hop','central']; nm={'self':'self-only','1hop':'1-hop','2hop':'2-hop','central':'all'}
x=np.arange(4); g2=[np.mean([r[f'{m}_p2'][0]-r['lp'] for r in allr]) for m in masks]; g16=[np.mean([r[f'{m}_p16'][0]-r['lp'] for r in allr]) for m in masks]
ax.bar(x-0.17,g2,0.34,color='white',edgecolor='k',lw=0.6,label='p = 2: no brain'); ax.bar(x+0.17,g16,0.34,color='0.35',edgecolor='k',lw=0.6,label='p = 16: brain broadcast')
for xi,v in zip(x-0.17,g2): arts.append(ax.text(xi,v+0.006,f'{v:.2f}',ha='center',va='bottom',fontsize=6.5))
for xi,v in zip(x+0.17,g16): arts.append(ax.text(xi,v+0.006,f'{v:.2f}',ha='center',va='bottom',fontsize=6.5))
ax.set_xticks(x,[nm[m] for m in masks]); ax.set_ylabel('distance from best possible'); ax.set_ylim(0,0.6); lg=ax.legend(frameon=False,loc='upper right',fontsize=7)
save(fig,'fig15_a',[lg]+arts)
fig,ax=plt.subplots(figsize=(3.1,2.6)); arts=[]
for m,mk,col in [('self','s','0.6'),('2hop','^','0.2')]:
    for p,fc in [(2,'white'),(16,col)]:
        ax.plot([r['lp'] for r in allr],[r[f'{m}_p{p}'][0] for r in allr],ls='none',marker=mk,mfc=fc,mec=col,ms=5,label=f'{nm[m]}, p = {p}')
ax.plot([0.9,1.5],[0.9,1.5],'k:',lw=0.8); ax.axhline(1,color='k',lw=0.6,ls='--'); arts.append(lab(ax,1.145,0.93,'dotted line = best possible',ha='right'))
ax.set_xlim(0.88,1.15); ax.set_ylim(0.9,1.65); ax.set_xlabel('best possible peak ratio (LP optimum)'); ax.set_ylabel('final peak stress ratio')
lg=ax.legend(frameon=False,loc='upper left',fontsize=7,handletextpad=0.2); save(fig,'fig15_b',[lg]+arts)
print('gen counts',{k:len(v) for k,v in G.items()},'hard',len(allr),'gap p2',[round(v,3) for v in g2],'p16',[round(v,3) for v in g16])
print('feasible gen all solved p16:',all(r[f'{m}_p16'][0]<=1.0 for v in G.values() for r in v if r['lp']<=0.9 for m in masks),
      'max feasible final p16',max(r[f'{m}_p16'][0] for v in G.values() for r in v if r['lp']<=0.9 for m in masks))
