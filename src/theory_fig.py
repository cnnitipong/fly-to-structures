"""Theory figure: decay of actuator influence with hop distance (fitted geometric law) and descent alignment of local directions."""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from pathlib import Path; from model import Truss
plt.rcParams.update({'font.size':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'font.family':'serif'})
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json')); P=root/'figures/panels'
h=json.load(open(root/'data/sensitivity_vs_hop.json')); m=np.array(h['median']); q25=np.array(h['q25']); q75=np.array(h['q75']); hh=np.arange(len(m))
b,a=np.polyfit(hh[1:],np.log(m[1:]),1); q=np.exp(b); C=np.exp(a)
cosv=[];err=[]
for n in ['T1','T2']:
    r=R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); D=np.full((T.M,T.M),99)
    for k in range(T.M):
        seen={k};fr=[k];D[k,k]=0;dd=0
        while fr and dd<8:
            dd+=1;nx=[j for i in fr for j in np.where(T.NB[i])[0] if j not in seen]
            for j in nx: seen.add(j);D[k,j]=dd
            fr=list(set(nx))
    for c in r['cases']:
        if not 0.9<c['lp']<1.5: continue
        e=c['removed'];Ad=A.copy();Ad[e]*=1e-3;act=Ad>1e-2*A;fd=T.forces(Ad);S=T.sens(Ad);fa=Ad
        for dl in [np.zeros(T.M),np.array(c['2hop']['delta'])*0.5]:
            f=fd+S@dl; rr=np.where(act,np.abs(f)/fa,0);ex=np.where(act,np.maximum(0,rr-0.95)*np.sign(f)/fa,0)
            if not ex.any(): continue
            G=ex[:,None]*S; g=G.sum(0); cr=[];er=[]
            for hop in range(5):
                M_=(D.T<=hop); den=((S*M_/fa[:,None])**2).sum(0)+1e-12; d=-(G*M_).sum(0)/den
                cr.append(-(g@d)/(np.linalg.norm(g)*np.linalg.norm(d))); er.append(np.linalg.norm(g-(G*M_).sum(0))/np.linalg.norm(g))
            cosv.append(cr); err.append(er)
cosv=np.array(cosv); err=np.array(err)
json.dump({'q':q,'C':C,'r2':float(1-((np.log(m[1:])-(a+b*hh[1:]))**2).sum()/((np.log(m[1:])-np.log(m[1:]).mean())**2).sum()),'cos_mean':cosv.mean(0).tolist(),'cos_min':cosv.min(0).tolist(),'err_mean':err.mean(0).tolist(),'n_states':len(cosv)},open(root/'data/theory.json','w'),indent=1)
fig,ax=plt.subplots(figsize=(3.1,2.6))
ax.fill_between(hh,q25,q75,color='0.85',lw=0); ax.plot(hh,m,'ko',mfc='white',ms=5,label='median, T2 marginal case'); xs=np.linspace(1,5,50); ax.plot(xs,C*q**xs,'k-',lw=1)
t=ax.text(1.6,0.25,r'$|S_{jk}|/|S_{kk}| \approx %.2f \times %.2f^{\,h}$'%(C,q),fontsize=8.5,bbox=dict(fc='white',ec='none',pad=0.5))
ax.set_yscale('log'); ax.set_xlabel('hops $h$ between members $j$ and $k$'); ax.set_ylabel('relative influence of actuator $k$'); lg=ax.legend(frameon=False,loc='lower left',fontsize=7)
fig.savefig(P/'figTH_a.pdf',bbox_inches='tight',bbox_extra_artists=[lg,t]); fig.savefig(P/'figTH_a.png',dpi=200,bbox_inches='tight',bbox_extra_artists=[lg,t]); plt.close(fig)
fig,ax=plt.subplots(figsize=(3.1,2.6)); x=np.arange(5)
ax.plot(x,cosv.mean(0),'k-o',mfc='white',ms=5); ax.fill_between(x,cosv.min(0),cosv.max(0),color='0.88',lw=0)
ax.plot(x,1-err.mean(0),'k--s',mfc='white',ms=4,lw=0.9); ax.axhline(0,color='k',lw=0.6)
ts=[ax.text(2.15,cosv.mean(0)[2]-0.13,r'$\cos(\mathbf{d}_h,-\nabla J)$',fontsize=8),ax.text(1.15,1-err.mean(0)[1]-0.03,r'$1-\|\nabla J-\mathbf{g}_h\|/\|\nabla J\|$',fontsize=8),
    ax.text(0.05,-0.2,'below zero: not a descent direction',fontsize=7)]
ax.set_xticks(x); ax.set_xlabel('communication radius $h$ (hops)'); ax.set_ylabel('alignment with the true gradient'); ax.set_ylim(-0.3,1.05)
fig.savefig(P/'figTH_b.pdf',bbox_inches='tight',bbox_extra_artists=ts); fig.savefig(P/'figTH_b.png',dpi=200,bbox_inches='tight',bbox_extra_artists=ts); plt.close(fig)
print(json.load(open(root/'data/theory.json')))
