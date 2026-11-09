"""Time-domain fire analysis (revision): ISO 834 heating for a duration t_h, then linear cooling as in EN 1991-1-2 Annex A
(Gamma = 1); steel temperatures from EN 1993-1-2 clause 4.2.5.1 (unprotected) or 4.2.5.2 (protected), with member-specific
section factors of circular hollow sections (D/t = 20) at a physical scale of 3 m bays and 8000 mm2 for the largest member.
Fire resistance = longest heating duration of the grid survived (impact, heating and full cooling), every shorter one survived."""
import sys, json, numpy as np; from pathlib import Path
import multihazard as mh, mh_param as mp, mh_cases as C; from mh_compare import central_lp
from model import hop_mask
root=Path(__file__).resolve().parent.parent
RHO_A=7850.; SIG=5.67e-8; AC=25.; EPS=0.7
PROT=dict(lam=0.12,dp=0.020,cp=1200.,rho=450.)        # sprayed/board insulation, 20 mm
def ca(t):
    t=np.asarray(t,float)
    return np.where(t<600,425+7.73e-1*t-1.69e-3*t**2+2.22e-6*t**3,np.where(t<735,666+13002/(738-np.minimum(t,737.9)),np.where(t<900,545+17820/(np.maximum(t,731.1)-731),650.)))
def gas(t_min,th):
    """ISO 834 to th minutes, then EN 1991-1-2 A(11)-(12) cooling with Gamma = 1."""
    if t_min<=th: return 20+345*np.log10(8*t_min+1)
    tm=th/60; rate=625 if tm<=0.5 else (250*(3-tm) if tm<2 else 250.)
    return max(20.,20+345*np.log10(8*th+1)-rate*(t_min-th)/60)
def steel_history(AmV,th,protected,dt=5.0,sample=5.0,tend_extra=300.):
    """steel temperature of each section factor in AmV (1/m), sampled every 'sample' minutes until cool."""
    n=len(AmV); ta=np.full(n,20.); out=[]; tg_old=20.; t=0.0; nxt=sample; tmax=th+tend_extra
    while t<tmax*60:
        t+=dt; tg=gas(t/60,th)
        if protected:
            p=PROT; c=ca(ta); phi=p['cp']*p['rho']/(c*RHO_A)*p['dp']*AmV
            d=p['lam']*AmV*(tg-ta)/(p['dp']*c*RHO_A*(1+phi/3))*dt-(np.exp(phi/10)-1)*(tg-tg_old)
            if tg>tg_old: d=np.maximum(d,0)
        else:
            h=AC*(tg-ta)+EPS*SIG*((tg+273)**4-(ta+273)**4); d=AmV/(ca(ta)*RHO_A)*h*dt
        ta=ta+d; tg_old=tg
        if t/60>=nxt-1e-9:
            out.append(ta.copy()); nxt+=sample
            if t/60>th and ta.max()<60 and tg<=20.5: break
    return np.array(out)
def section_factor(A):
    Aphys=8000.*A/A.max(); tw=np.sqrt(Aphys/(20*np.pi)); return 1000./tw    # Am/V = 1/t for a thin CHS, 1/m
def simulate_t(T,FS,A,e0,zone,hist,u0,policy,load,RU=mh.RU,stroke=5.0,win=120,target=0.95,resid=0.0,cfrac=0.15,kcf=None):
    """hist: (n_increments, len(zone)) steel temperatures. policy: ('none',) ('grad',mask,p) ('lp',)."""
    M=T.M; alive=np.ones(M,bool); alive[e0]=False; temp=np.full(M,20.); dc=np.zeros(M); dm0=stroke*T.L; fail=[]; buck=np.zeros(M,bool); collapse=False
    kind=policy[0]
    def state(res=1e-3):
        k=A*mh.kE(temp)/T.L*np.where(alive,1,res); fat=A*mh.ky(temp); fac=A*(kcf or mh.kc)(temp); dth=mh.eth(temp)*T.L*(temp>20)
        fres=np.where(buck,-resid*fac,0.)                       # post-buckling residual force of buckled members
        Bf=FS.Bf; K=Bf.T@(k[:,None]*Bf); Ki=np.linalg.inv(K); d=dc+dth
        u=Ki@(load*FS.F+Bf.T@(k*d)-Bf.T@fres); f=k*(Bf@u-d)+fres
        S=(k[:,None]*Bf)@Ki@(Bf.T*k[None,:])-np.diag(k)
        fa=np.where(f>=0,fat,fac); r=np.where(alive,np.abs(f)/fa,0.); return f,u,S,fa,r,fat,fac
    def cascade():
        nonlocal collapse
        while True:
            f,u,S,fa,r,fat,fac=state()
            if np.abs(u).max()>100*u0 or len(fail)>cfrac*M or (len(fail)>0 and np.abs(state(1e-8)[1]).max()>100*u0): collapse=True; return
            x=r/np.where(f>=0,np.minimum(RU,mh.ru(temp)),1.0); j=int(np.argmax(x))
            if x[j]<=1.0: return
            alive[j]=False; fail.append(j)
            if f[j]<0 and resid>0: buck[j]=True
    def control(steps):
        nonlocal dc
        if collapse or kind=='none': return
        f,u,S,fa,r,fat,fac=state(); dm=np.where(alive,dm0,0.)
        if kind=='lp': dc=np.clip(central_lp(f,S,fat,fac,alive,dm,dc),-dm,dm); return
        mask,p=policy[1],policy[2]; Sm=S*mask; den=((Sm/fa[:,None])**2).sum(0)+1e-12; d0=dc.copy()
        for _ in range(steps):
            ff=f+S@(dc-d0); fa2=np.where(ff>=0,fat,fac); rr=np.where(alive,np.abs(ff)/fa2,0.); ov=np.where(alive,np.maximum(0,rr-target),0.)
            if p>2 and ov.max()>0: ov=ov*(ov/ov.max())**(p-2)
            g=((ov*np.sign(ff)/fa2)[:,None]*Sm).sum(0); dc=np.clip(dc-0.2*g/den,-dm,dm)
    control(3*win); cascade()
    if collapse: return dict(collapse=True,stage='impact',failed=len(fail))
    for row in hist:
        temp[zone]=row; control(win); cascade()
        if collapse: return dict(collapse=True,stage='fire',failed=len(fail))
    return dict(collapse=False,failed=len(fail))
def setup_any(name):
    if name in ('T1','T2','T3'):
        T,A,FS,u0,cases=mp.setup(name); return T,A,FS,u0,cases
    S=json.load(open(root/f'data/mhc_{name}.json')); T=C.STRUCT[name](); A=np.array(S['A']); FS=T.FS
    u0=np.abs(FS.solve(A/T.L,np.zeros(T.M))[1]).max(); cases=[c['removed'] for c in S['cases'] if 'tcr' in c]
    return T,A,FS,u0,cases
GRIDS={'prot':[15,30,45,60,90,120,180,240],'unprot':[5,10,15,20,25,30,40]}
def resistance(T,FS,A,e0,zone,u0,policy,load,prot,cache,**kw):
    """returns (fire resistance: longest heating survived, failed members there, damage-free resistance: longest heating
    with no member failed besides the removed one, collapse stage or None)"""
    t_ok=0; nf=None; t_free=0; free=True
    for th in GRIDS['prot' if prot else 'unprot']:
        key=(th,prot)
        if key not in cache: cache[key]=steel_history(section_factor(A)[zone],th,prot)
        o=simulate_t(T,FS,A,e0,zone,cache[key],u0,policy,load,**kw)
        if o['collapse']: return t_ok,nf,t_free,o['stage']
        t_ok=th; nf=o['failed']
        if free and o['failed']==0: t_free=th
        else: free=False
    return t_ok,nf,t_free,None
def policies_t(T):
    return {'none':('none',),'self':('grad',hop_mask(T.NB,0),2),'2hop':('grad',hop_mask(T.NB,2),2),'central':('grad',np.ones((T.M,T.M),bool),2),
            '2hop_brain':('grad',hop_mask(T.NB,2),16),'lp':('lp',)}
if __name__=='__main__':
    name=sys.argv[1]; conf=sys.argv[2]   # e.g. prot_0.6, unprot_0.6, prot_1.0
    prot=conf.startswith('prot'); load=float(conf.split('_')[1])
    T,A,FS,u0,cases=setup_any(name); POL=policies_t(T)
    if len(sys.argv)>3: POL={k:v for k,v in POL.items() if k in sys.argv[3].split(',')}
    p=root/f'data/mht_{name}.json'; out=json.load(open(p)) if p.exists() else {}
    res=out.get(conf,{})
    for k,pol in POL.items():
        if k in res: continue
        r=[]
        for e0 in cases:
            zone=mp.zone_of(T,e0,1.5); cache={}
            r.append(resistance(T,FS,A,e0,zone,u0,pol,load,prot,cache))
        res[k]=r; out[conf]=res; json.dump(out,open(p,'w'))
        print(name,conf,k,round(np.mean([x[0] for x in r]),1),[x[0] for x in r],[x[1] for x in r],flush=True)
