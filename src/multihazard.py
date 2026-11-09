"""Sequential multi-hazard study: impact (member loss) -> fire in the zone of the impact -> cooling, with cascading
rupture of overloaded members, under each information structure (v9: FE-calibrated compressive capacity, EN 1993-1-2 Annex A rupture limit). Quasi-static, linear elastic between events.
Fire: EN 1993-1-2 reduction factors k_y(theta), k_E(theta) and thermal elongation of carbon steel (S355, eps_y=355/210000),
applied to all members whose midpoint lies within 1.5 bay lengths of the removed member (fire started by the impact).
Rupture: a member still stressed above r_u = f_u/f_y = 470/355 times its (temperature-reduced) yield stress at the end of a
control window ruptures (members between 1 and r_u yield but hold); failures are applied one at a time, worst first.
Collapse: a mechanism forms (largest displacement > 100 x intact) or more than 15 percent of members have failed."""
import sys, json, numpy as np; from pathlib import Path; from scipy.optimize import linprog
from model import Truss, hop_mask; from run_all_helpers import size
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json'))
EPSY=355/210000; RU=470/355
TH=np.array([20,100,200,300,400,500,600,700,800]); KY=np.array([1,1,1,1,1,.78,.47,.23,.11]); KE=np.array([1,1,.9,.8,.7,.6,.31,.13,.09])
def ky(t): return np.interp(t,TH,KY)
def kE(t): return np.interp(t,TH,KE)
ALPHA=0.65*np.sqrt(235/355); LB=0.5     # EN 1993-1-2 fire buckling curve, non-dimensional slenderness 0.5 at 20 C
def chi(t):
    lt=LB*np.sqrt(ky(t)/kE(t)); ph=0.5*(1+ALPHA*lt+lt**2); return 1/(ph+np.sqrt(ph**2-lt**2))
def kc_en(t,lb=None):
    """EN 1993-1-2 fire buckling factor relative to its own value at 20 C (used up to version 8; kept for comparison)"""
    lb=LB if lb is None else lb; lt=lb*np.sqrt(ky(t)/kE(t)); ph=0.5*(1+ALPHA*lt+lt**2); c=1/(ph+np.sqrt(ph**2-lt**2))
    l0=lb; p0=0.5*(1+ALPHA*l0+l0**2); return ky(t)*c/(1/(p0+np.sqrt(p0**2-l0**2)))
_FEC=json.load(open(root/'data/fe_capacity.json'))
_FT={float(k):(np.array([float(x) for x in v]),np.array(list(v.values()))/v['20']) for k,v in _FEC.items()}
def kc(t,lb=None):
    """compressive capacity relative to the ambient design: buckling resistance of an imperfect CHS member (bow L/1000) with
    the EN 1993-1-2 stress-strain law (OpenSees, Steel01Thermal), normalised by its value at 20 C; tabulated for slenderness
    0.2, 0.5 and 1.0 and interpolated in temperature and slenderness"""
    lb=LB if lb is None else lb; ls=sorted(_FT); t=np.asarray(t,float)
    if lb<=ls[0]: return np.interp(t,*_FT[ls[0]])
    if lb>=ls[-1]: return np.interp(t,*_FT[ls[-1]])
    i=np.searchsorted(ls,lb); a,b=ls[i-1],ls[i]; w=(lb-a)/(b-a); return (1-w)*np.interp(t,*_FT[a])+w*np.interp(t,*_FT[b])
def ru(t):
    """tension rupture limit relative to the temperature-reduced yield strength: f_u/f_y below 300 C, falling linearly to 1
    at 400 C (EN 1993-1-2, Annex A: no strain hardening at 400 C and above)"""
    return np.interp(t,[20.,300.,400.,1200.],[RU,RU,1.0,1.0])
def eth(t): return np.where(t>20,1.2e-5*t+0.4e-8*t**2-2.416e-4,0.)/EPSY   # thermal strain in yield strains
class Fast:
    def __init__(s,T):
        s.T=T; d=T.dim; s.B=np.zeros((T.M,d*T.N))
        for e,(i,j) in enumerate(T.el): s.B[e,d*i:d*i+d]=-T.c[e]; s.B[e,d*j:d*j+d]=T.c[e]
        s.Bf=s.B[:,T.free]; s.F=T.F[T.free]
    def solve(s,k,delta,lam=1.0):
        K=s.Bf.T@(k[:,None]*s.Bf); Ki=np.linalg.inv(K); u=Ki@(lam*s.F+s.Bf.T@(k*delta)); f=k*(s.Bf@u-delta)
        S=(k[:,None]*s.Bf)@Ki@(s.Bf.T*k[None,:])-np.diag(k); fL=k*(s.Bf@(Ki@s.F)); return f,u,S,fL
def lam_max(fL,fS,fa,alive):
    """largest load factor with |lam fL + fS| <= fa for every live member (fS = self-stress from imposed elongations)."""
    up=[]
    for a,b,c in zip(fL[alive],fS[alive],fa[alive]):
        if abs(a)<1e-12: continue
        up.append(max((c-b)/a,(-c-b)/a))
    return float(min(up))
def lam_lp(fL,S,fa,alive,dm,fS0):
    """best residual load factor any controller could reach: max lam s.t. |lam fL + fS0 + S d| <= fa, |d| <= stroke."""
    M=len(fL); idx=np.where(alive)[0]; c=np.zeros(M+1); c[-1]=-1; Au=[]; bu=[]
    for j in idx:
        r=np.zeros(M+1); r[:M]=S[j]; r[-1]=fL[j]; Au.append(r); bu.append(fa[j]-fS0[j])
        r=np.zeros(M+1); r[:M]=-S[j]; r[-1]=-fL[j]; Au.append(r); bu.append(fa[j]+fS0[j])
    res=linprog(c,A_ub=np.array(Au),b_ub=np.array(bu),bounds=[(-d,d) for d in dm]+[(0,None)],method='highs')
    return float(res.x[-1]) if res.success else None
def simulate(T,FS,A,e0,zone,thmax,mask,p,u0,nfire=8,win=120,gain=0.2,target=0.95,snaps=None):
    M=T.M; alive=np.ones(M,bool); alive[e0]=False; temp=np.full(M,20.); dc=np.zeros(M); dm0=5.0*T.L; fail=[]; failT=[]; log=[]; collapse=False; trace=[]
    ctrl=mask is not None; Sm_mask=mask
    def state(res=1e-3):
        k=A*kE(temp)/T.L*np.where(alive,1,res); fat=A*ky(temp); fac=A*kc(temp); dth=eth(temp)*T.L*(temp>20)
        f,u,S,fL=FS.solve(k,dc+dth); fa=np.where(f>=0,fat,fac); r=np.where(alive,np.abs(f)/fa,0.); return f,u,S,fL,fa,r,dth,fat,fac
    def cascade():
        nonlocal collapse
        while True:
            f,u,S,fL,fa,r,_,fat,fac=state()
            if np.abs(u).max()>100*u0 or len(fail)>0.15*M or (len(fail)>0 and np.abs(state(1e-8)[1]).max()>100*u0): collapse=True; return
            x=r/np.where(f>=0,ru(temp),1.0); j=int(np.argmax(x))   # tension: rupture above f_u; compression: buckling above capacity
            if x[j]<=1.0: return
            alive[j]=False; fail.append(j); failT.append(float(temp.max()))
    def control(steps):
        nonlocal dc
        if collapse: return
        if not ctrl: trace.extend([float(state()[5].max())]*(steps//10)); return
        f,u,S,fL,fa,r,dth,fat,fac=state(); dm=np.where(alive,dm0,0.); Sm=S*Sm_mask; den=((Sm/fa[:,None])**2).sum(0)+1e-12
        d0=dc.copy()
        for _ in range(steps):
            ff=f+S@(dc-d0)
            fa=np.where(ff>=0,fat,fac); rr=np.where(alive,np.abs(ff)/fa,0.); ov=np.where(alive,np.maximum(0,rr-target),0.)
            if p>2 and ov.max()>0: ov=ov*(ov/ov.max())**(p-2)
            if _%10==0: trace.append(float(rr.max()))
            g=((ov*np.sign(ff)/fa)[:,None]*Sm).sum(0); dc=np.clip(dc-gain*g/den,-dm,dm)
    def rec(stage):
        f,u,S,fL,fa,r,dth,fat,fac=state(); log.append(dict(stage=stage,peak=float(r.max()),failed=len(fail),collapse=collapse))
        if snaps is not None: snaps.append(dict(stage=stage,r=r.copy(),f=f.copy(),dc=dc.copy(),alive=alive.copy(),temp=temp.copy()))
    rec('impact')
    control(3*win); cascade(); rec('impact+control')
    peakfire=0.
    for th in np.linspace(20,thmax,nfire+1)[1:]:
        if collapse: break
        temp[zone]=th; f,u,S,fL,fa,r,_,fat,fac=state(); peakfire=max(peakfire,r.max())
        control(win); cascade()
    rec('fire')
    for th in np.linspace(thmax,20,nfire+1)[1:]:
        if collapse: break
        temp[zone]=th; control(win); cascade()
    rec('cooled')
    out=dict(log=log,failed=fail,fail_T=failT,collapse=collapse,peak_fire_onset=float(peakfire),act=float(np.abs(dc).sum()),trace=trace)
    if not collapse:
        f,u,S,fL,fa,r,dth,fat,fac=state(); fS=f-fL; out['lam']=lam_max(fL,fS,fa,alive)
        out['lam_lp']=lam_lp(fL,S,fa,alive,np.where(alive,dm0,0.),fS-S@dc) if ctrl else None
        out['final']=float(r.max())
    return out
if __name__=='__main__':
    name=sys.argv[1]; r=R[name]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); FS=Fast(T)
    k0=A/T.L; f0,u,S0,fL0=FS.solve(k0,np.zeros(T.M)); u0=np.abs(u).max(); assert np.allclose(f0,np.array(r['f0']),atol=1e-8)
    lam0=lam_max(fL0,f0-fL0,A,np.ones(T.M,bool))
    X=T.nodes; mid=(X[T.el[:,0]]+X[T.el[:,1]])/2
    pol={'none':(None,2),'self':(hop_mask(T.NB,0),2),'1hop':(hop_mask(T.NB,1),2),'2hop':(hop_mask(T.NB,2),2),'central':(np.ones((T.M,T.M),bool),2),
         '1hop_brain':(hop_mask(T.NB,1),16),'2hop_brain':(hop_mask(T.NB,2),16)}
    res=dict(lam_intact=lam0,cases=[])
    for c in r['cases']:
        e0=c['removed']; zone=np.where(np.linalg.norm(mid-mid[e0],axis=1)<=1.5)[0]; zone=zone[zone!=e0]
        row=dict(removed=e0,zone=zone.tolist(),lp=c['lp'],r0=c['r0'])
        for th in [150,200,250,300,350,400,450,500,550,600,650,700]:
            for pk,(m,p) in pol.items(): row[f'{pk}_{th}']=simulate(T,FS,A,e0,zone,th,m,p,u0)
        res['cases'].append(row); print(name,e0,len(zone),{k:(v['collapse'],len(v['failed']),round(v.get('lam',0),2)) for k,v in row.items() if k.endswith('_600')},flush=True)
    json.dump(res,open(root/f'data/mh_{name}.json','w'))
