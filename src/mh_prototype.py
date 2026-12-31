"""P1: truss with the topology, dimensions and twelve actuator positions of the shape-morphing prototype of
Reksowardojo et al. (2025, doi 10.1155/stc/8827609), 6.6 m span, sized by the rule of the other systems because the
individual sections are not published. Impact, fire and cooling with every member and with the twelve members actuated."""
import json, numpy as np; from concurrent.futures import ProcessPoolExecutor
import mh_cases as C, mh_param as mp, multihazard as mh
from pathlib import Path; root=Path(__file__).resolve().parent.parent
ACT=[27,28,32,33,36,37,38,39,42,43,46,49]        # one-based element numbers of their Fig. 2
def prototype():
    b=1.1; X=[(b*i,0.,0.) for i in range(7)]+[(b*i,1.,0.) for i in range(7)]+[(b*(i+.5),.5,-0.158) for i in range(6)]
    el=[(i,i+1) for i in range(1,7)]+[(i,i+1) for i in range(8,14)]+[(i,i+7) for i in range(1,8)]+[(8,2),(2,10),(10,4),(4,12),(12,6),(6,14)]
    for k in range(1,7):
        c=14+k; w=[(k,c),(c,k+1),(c,k+8),(k+7,c)]; el+=[w[0],w[1],w[3],w[2]] if k==2 else w
    el+=[(14+i,15+i) for i in range(1,6)]; el=[(i-1,j-1) for i,j in el]
    fixed=[3*(i-1)+k for i in (1,8) for k in range(3)]+[3*(i-1)+k for i in (7,14) for k in (1,2)]
    F=np.zeros(60)
    for i in (*range(2,7),*range(9,14)): F[3*(i-1)+2]=-0.1
    return C.Custom(X,el,fixed,F)
T=prototype(); A=C.size(T); FS=T.FS; f0,u,S0,_=FS.solve(A/T.L,np.zeros(T.M)); u0=np.abs(u).max(); RED=-np.diag(S0)/(A/T.L)
def one(e):
    zone=mp.zone_of(T,e,1.5*1.1); POL=mp.policies(T); some=np.zeros(T.M); some[np.array(ACT)-1]=1; out=dict(removed=int(e+1),zone=len(zone))
    k=A/T.L*np.where(np.arange(T.M)==e,1e-3,1); f,_,S,_=FS.solve(k,np.zeros(T.M)); live=np.arange(T.M)!=e; out['r0']=float((np.abs(f)/A)[live].max())
    for tag,am in (('all',np.ones(T.M)),('twelve',some)):
        out['lp_'+tag]=C.lp_opt(f,S,A,live,5.0*T.L*am*live+1e-12)
        for p in ('none','self','2hop','central'):
            if tag=='twelve' and p=='none': continue
            for lr in (1.0,0.6):
                P=dict(mp.BASE,load=lr); t,nf=mp.tcr(T,FS,A,e,zone,*POL[p],u0,P,am); o=mp.simulate2(T,FS,A,e,zone,150,*POL[p],u0,dict(P,impact_only=True),am,np.random.default_rng(0))
                out[f'{p}_{tag}_{lr}']=[t,nf,bool(o['collapse']),o['failed']]
    return out
if __name__=='__main__':
    zero=[int(i+1) for i in np.where(RED<1e-9)[0]]; print('zero redundancy',zero,'degree',RED.sum(),'peak',(np.abs(f0)/A).max())
    todo=[e for e in range(T.M) if RED[e]>1e-9 and abs(f0[e])>1e-9]          # the others leave a mechanism or carry nothing
    with ProcessPoolExecutor(4) as ex: res=list(ex.map(one,todo))
    json.dump(dict(redundancy=RED.tolist(),A=A.tolist(),f0=f0.tolist(),cases=res),open(root/'data/mhc_P1.json','w'))
    for r in res: print({k:(round(v,2) if isinstance(v,float) else v) for k,v in r.items()})
