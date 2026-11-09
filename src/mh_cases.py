"""Additional case-study structures for the multi-hazard study: an X-braced Pratt bridge truss, a double-layer square-on-square
space grid roof and an X-braced multi-storey frame. Each is sized fully stressed (80 percent, minimum area 25 percent of the
largest), the twelve most loaded members are candidate impact cases (identical responses counted once), and every case is run
through impact -> fire -> cooling for each controller (mh_param.simulate2 with the base parameters) with the ideal LP bound."""
import sys, json, numpy as np; from pathlib import Path
import multihazard as mh, mh_param as mp; from model import hop_mask; from run_all_helpers import lp_opt
from scipy.optimize import linprog
def lp_peak(f,S,fat,fac,alive,dm):
    M=len(f); idx=np.where(alive)[0]; cc=np.zeros(M+1); cc[-1]=1; Au=[]; bu=[]
    for j in idx:
        r=np.zeros(M+1); r[:M]=S[j]; r[-1]=-fat[j]; Au.append(r); bu.append(-f[j])
        r=np.zeros(M+1); r[:M]=-S[j]; r[-1]=-fac[j]; Au.append(r); bu.append(f[j])
    res=linprog(cc,A_ub=np.array(Au),b_ub=np.array(bu),bounds=[(-d,d) for d in dm]+[(0,None)],method='highs')
    return float(res.x[-1]) if res.success else None
root=Path(__file__).resolve().parent.parent
class Custom:
    def __init__(s,nodes,el,fixed,F):
        s.nodes=np.array(nodes,float); s.dim=s.nodes.shape[1]; s.N=len(s.nodes); s.el=np.array(el); s.M=len(s.el)
        d=s.nodes[s.el[:,1]]-s.nodes[s.el[:,0]]; s.L=np.linalg.norm(d,axis=1); s.c=d/s.L[:,None]
        s.fixed=sorted(fixed); s.free=np.setdiff1d(np.arange(s.dim*s.N),s.fixed); s.F=np.array(F,float)
        inc=np.zeros((s.M,s.N),bool); inc[np.arange(s.M),s.el[:,0]]=True; inc[np.arange(s.M),s.el[:,1]]=True
        s.NB=(inc@inc.T.astype(int))>0; np.fill_diagonal(s.NB,False); s.FS=mh.Fast(s)
    def forces(s,A,delta=None): return s.FS.solve(A/s.L,np.zeros(s.M) if delta is None else delta)[0]
def bridge(n=12,h=1.5):
    nodes=[(i,0.) for i in range(n+1)]+[(i,h) for i in range(n+1)]; b=lambda i:i; t=lambda i:n+1+i; el=[]
    for i in range(n): el+= [(b(i),b(i+1)),(t(i),t(i+1)),(b(i),t(i+1)),(t(i),b(i+1))]
    for i in range(n+1): el.append((b(i),t(i)))
    fixed=[0,1,2*n+1]; F=np.zeros(2*len(nodes))
    for i in range(1,n): F[2*b(i)+1]=-1.0/(n-1)
    return Custom(nodes,el,fixed,F)
def roof(n=6,h=np.sqrt(0.5)):
    top=[(i,j,h) for i in range(n+1) for j in range(n+1)]; bot=[(i+.5,j+.5,0.) for i in range(n) for j in range(n)]; nodes=top+bot
    T=lambda i,j:i*(n+1)+j; B=lambda i,j:(n+1)**2+i*n+j; el=[]
    for i in range(n+1):
        for j in range(n+1):
            if i<n: el.append((T(i,j),T(i+1,j)))
            if j<n: el.append((T(i,j),T(i,j+1)))
    for i in range(n):
        for j in range(n):
            if i<n-1: el.append((B(i,j),B(i+1,j)))
            if j<n-1: el.append((B(i,j),B(i,j+1)))
            el+=[(B(i,j),T(i,j)),(B(i,j),T(i+1,j)),(B(i,j),T(i,j+1)),(B(i,j),T(i+1,j+1))]
    fixed=[]; F=np.zeros(3*len(nodes)); inner=[(i,j) for i in range(1,n) for j in range(1,n)]
    for i in range(n+1):
        for j in range(n+1):
            if i in (0,n) or j in (0,n): fixed+=[3*T(i,j)+k for k in range(3)]
    for (i,j) in inner: F[3*T(i,j)+2]=-1.0/len(inner)
    return Custom(nodes,el,fixed,F)
def frame(bays=3,storeys=6,wind=0.15):
    nodes=[(x,y) for y in range(storeys+1) for x in range(bays+1)]; N=lambda x,y:y*(bays+1)+x; el=[]
    for y in range(storeys+1):
        for x in range(bays+1):
            if x<bays and y>0: el.append((N(x,y),N(x+1,y)))
            if y<storeys: el.append((N(x,y),N(x,y+1)))
            if x<bays and y<storeys: el+=[(N(x,y),N(x+1,y+1)),(N(x+1,y),N(x,y+1))]
    fixed=[2*N(x,0)+k for x in range(bays+1) for k in range(2)]; F=np.zeros(2*len(nodes))
    for y in range(1,storeys+1):
        for x in range(bays+1): F[2*N(x,y)+1]=-1.0/(storeys*(bays+1))
        F[2*N(0,y)]=wind/storeys
    return Custom(nodes,el,fixed,F)
STRUCT={'B1':bridge,'R1':roof,'F1':frame}
def size(T,util=0.8,amin=0.25,it=8):
    A=np.ones(T.M)
    for _ in range(it): f=T.forces(A); A=np.maximum(np.abs(f)/util,amin*np.abs(f).max()/util)
    return A
if __name__=='__main__':
    name=sys.argv[1]; T=STRUCT[name](); A=size(T); FS=T.FS; f0,u,S0,fL0=FS.solve(A/T.L,np.zeros(T.M)); u0=np.abs(u).max()
    print(name,'nodes',T.N,'members',T.M,'max r intact',round(float((np.abs(f0)/A).max()),3),'cond',f'{np.linalg.cond(FS.Bf.T@((A/T.L)[:,None]*FS.Bf)):.1e}',flush=True)
    POL=mp.policies(T); cases=[]; seen=[]
    for e in np.argsort(-np.abs(f0)):
        if len(cases)>=12: break
        Ad=A.copy(); Ad[e]*=1e-3; f,uu,S,fL=FS.solve(Ad/T.L,np.zeros(T.M)); Am=A.copy(); Am[e]*=1e-8; uu=FS.solve(Am/T.L,np.zeros(T.M))[1]; act=np.ones(T.M,bool); act[e]=False
        sig=tuple(np.round(np.sort(np.abs(f[act])/A[act]),6))
        if any(np.allclose(sig,s0,atol=1e-6) for s0 in seen): continue
        seen.append(sig); r0=float((np.abs(f)/A)[act].max()); mech=np.abs(uu).max()>100*u0
        if r0<=1.0: continue
        lp=None if mech else lp_opt(f,S,A,act,5.0*T.L)
        cases.append(dict(removed=int(e),r0=r0,mechanism=bool(mech),lp=lp))
    print(name,'cases',[(c['removed'],round(c['r0'],2),c['lp'] and round(c['lp'],2)) for c in cases],flush=True)
    for c in cases:
        e0=c['removed']; zone=mp.zone_of(T,e0,1.5); c['zone']=zone.tolist()
        imp={}
        for k,(m,p) in POL.items():
            o=mp.simulate2(T,FS,A,e0,zone,mp.GRID[0],m,p,u0,dict(mp.BASE,impact_only=True),np.ones(T.M),np.random.default_rng(0))
            imp[k]=dict(collapse=o['collapse'],failed=o['failed'])
        c['impact']=imp
        if any(not v['collapse'] for k,v in imp.items() if k!='none') or not imp['none']['collapse']:
            c['tcr']={k:mp.tcr(T,FS,A,e0,zone,m,p,u0,mp.BASE,np.ones(T.M)) for k,(m,p) in POL.items()}
            alive=np.ones(T.M,bool); alive[e0]=False; it=20
            for th in mp.GRID:
                temp=np.full(T.M,20.); temp[zone]=th; k=A*mh.kE(temp)/T.L*np.where(alive,1,1e-3)
                f,uu,S,fL=FS.solve(k,mh.eth(temp)*T.L*(temp>20)); t=lp_peak(f,S,mh.ru(temp)*A*mh.ky(temp),A*mh.kc(temp),alive,np.where(alive,5.0*T.L,0.))
                if t is None or t>1.0: break
                it=th
            c['ideal_tcr']=it if (c['lp'] is not None and c['lp']<=1.0) else None
        print(name,e0,'lp',c['lp'] and round(c['lp'],2),'zone',len(zone),{k:(v['collapse'],v['failed']) for k,v in imp.items()},c.get('tcr'),c.get('ideal_tcr'),flush=True)
    json.dump(dict(name=name,N=T.N,M=T.M,nodes=T.nodes.tolist(),el=T.el.tolist(),A=A.tolist(),cases=cases),open(root/f'data/mhc_{name}.json','w'))
