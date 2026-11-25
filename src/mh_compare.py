"""Comparison of the fly-inspired local law with alternative strategies in the impact -> fire -> cooling sequence:
passive strengthening (all areas x alpha, no actuators), passive fire protection (steel temperature reduced to
20 + eta (theta - 20)), an online centralised LP controller (intact, or lost when the fire starts), decentralised model
predictive control (members in turn solve an LP over their own elongation with the constraints of all members within two
hops, sequential sweeps),
consensus ADMM on the two-hop-truncated LP with R message rounds per control window, and two-hop control that loses
the sensors and actuators of heated members (local electronics destroyed by the fire)."""
import sys, json, numpy as np; from pathlib import Path; from scipy.optimize import linprog
from model import Truss, hop_mask; import multihazard as mh; import mh_param as mp
root=Path(__file__).resolve().parent.parent
def _lp(Ss,f,fat,fac,lo,hi,w=1e-3):
    """min t + w sum|D| s.t. -t fac <= f + Ss D <= t fat, lo <= D <= hi.  Returns D."""
    m,n=Ss.shape; I=np.eye(n); Z=np.zeros((m,n))
    c=np.r_[np.zeros(n),w*np.ones(n),1.0]
    Au=np.vstack([np.hstack([Ss,Z,-fat[:,None]]),np.hstack([-Ss,Z,-fac[:,None]]),np.hstack([I,-I,np.zeros((n,1))]),np.hstack([-I,-I,np.zeros((n,1))])])
    bu=np.r_[-f,f,np.zeros(2*n)]
    res=linprog(c,A_ub=Au,b_ub=bu,bounds=[(l,h) for l,h in zip(lo,hi)]+[(0,None)]*n+[(0,None)],method='highs')
    return res.x[:n] if res.success else np.zeros(n)
def central_lp(f,S,fat,fac,alive,dm,dc):
    """online centralised LP: smallest peak ratio over all live members, small penalty on the moves; returns new delta."""
    idx=np.where(alive)[0]; return dc+_lp(S[idx],f[idx],fat[idx],fac[idx],-dm-dc,dm-dc)
def local_lp(f,S,fat,fac,alive,dm,dc,nb_cols,k,nb_rows):
    """member k: LP over the moves of the members in nb_cols (here k alone) with the constraints of the members in nb_rows;
    returns the new delta_k."""
    rows=[j for j in nb_rows if alive[j]]; cols=[i for i in nb_cols if dm[i]>0]
    if k not in cols or not rows: return dc[k]
    cols=np.array(cols); D=_lp(S[np.ix_(rows,cols)],f[rows],fat[rows],fac[rows],-dm[cols]-dc[cols],dm[cols]-dc[cols])
    return dc[k]+D[list(cols).index(k)]
class ADMM:
    """consensus ADMM on min t s.t. |f_j + sum_{i in N(j)} S_ji d_i| <= t fa_j, |d|<=dm, with N(j) the two-hop set.
    each member j holds a local copy of (d_N(j), t); z is the consensus; u the scaled duals; one round = one message exchange."""
    def __init__(s,NB2,M,rho=0.2): s.N=[np.where(NB2[j])[0] for j in range(M)]; s.M=M; s.rho=rho; s.reset()
    def reset(s): s.x=[np.zeros(len(n)+1) for n in s.N]; s.u=[np.zeros(len(n)+1) for n in s.N]; s.z=np.zeros(s.M); s.t=0.0
    def run(s,f,S,fa_sgn,alive,dm,dc,R):
        # variables are moves Dd = d - dc; constraint for member j uses its sign-dependent capacity
        M=s.M; z=s.z*0; t=0.0; s.reset()
        for _ in range(R):
            for j in range(M):
                n=s.N[j]; v=np.r_[z[n],t]-s.u[j]; x=v.copy(); x[-1]-=1.0/(M*s.rho)
                if alive[j]:
                    b=S[j,n]; a=f[j]; c=fa_sgn[j]
                    for sg in (1,-1):   # project onto sg*(a + b.d) <= c t if violated
                        nvec=np.r_[sg*b,-c]; h=-sg*a; g=nvec@x-h
                        if g>0: x=x-g/(nvec@nvec)*nvec
                x[:-1]=np.clip(x[:-1],-dm[n]-dc[n],dm[n]-dc[n]); s.x[j]=x
            num=np.zeros(M); cnt=np.zeros(M); tt=0.0
            for j in range(M): n=s.N[j]; num[n]+=s.x[j][:-1]+s.u[j][:-1]; cnt[n]+=1; tt+=s.x[j][-1]+s.u[j][-1]
            z=np.where(cnt>0,num/np.maximum(cnt,1),0.); z=np.clip(z,-dm-dc,dm-dc); t=tt/M
            for j in range(M): n=s.N[j]; s.u[j]+=s.x[j]-np.r_[z[n],t]
        return dc+z
def simulate3(T,FS,A0,e0,zone,thmax,u0,kind,P,NB2=None,mask=None,R=50,alpha=1.0,eta=1.0,zoneloss=False,NB1=None,NB3=None,
              lock=False,zsense=False,tdev=None,smodel='exact',zerr=0.0,ztarget=None):
    """zoneloss: the heated members lose their devices once the fire starts (or, with tdev, once the zone exceeds tdev).
    lock=False: a lost actuator returns to zero; lock=True: it stays locked at the elongation it had when it was lost.
    zsense=False: the lost members send no signal; zsense=True: their forces stay known (thermocouples and the model, or
    equilibrium from the cool neighbours), so the cool members can still act on the overload of the heated ones.
    smodel: the sensitivity matrix the members use in Eq. (2): 'exact' (damaged, heated, current), 'impact' (updated once for
    the lost member, at 20 C, never for heating or later failures) or 'intact' (never updated). The truss itself always
    responds with the exact matrix.
    zerr: with zsense, the estimated force of each heated member is off by a fixed factor 1 + zerr*z, z ~ N(0,1) drawn once
    per member and case (seeded by the lost member), as for an error of the thermocouples or of the model.
    ztarget: with zsense, a lower target utilisation for the heated members, whose forces are estimated."""
    A=A0*alpha; M=T.M; alive=np.ones(M,bool); alive[e0]=False; temp=np.full(M,20.); dc=np.zeros(M); dm0=P['stroke']*T.L; fail=[]; collapse=False; fire_on=False
    dlock=None; Smod={}
    def S_model(S):
        if smodel=='exact': return S
        if smodel not in Smod:
            k=A/T.L*(np.where(np.arange(M)==e0,1e-3,1.0) if smodel=='impact' else 1.0); Smod[smodel]=FS.solve(k,np.zeros(M),lam=P['load'])[2]
        return Smod[smodel]
    win=P['win']; target=P['target']; adm=ADMM(NB2,M) if kind=='admm' else None
    def steel(t): return 20+eta*(t-20)
    def state(res=1e-3):
        ts=np.where(temp>20,steel(temp),20.); k=A*mh.kE(ts)/T.L*np.where(alive,1,res); fat=A*mh.ky(ts); fac=A*mp.kc(ts,P['lb']); dth=mh.eth(ts)*T.L*(ts>20)
        f,u,S,fL=FS.solve(k,dc+dth,lam=P['load']); fa=np.where(f>=0,fat,fac); r=np.where(alive,np.abs(f)/fa,0.); return f,u,S,fL,fa,r,fat,fac
    def cascade(st):
        nonlocal collapse
        while True:
            f,u,S,fL,fa,r,fat,fac=state()
            if np.abs(u).max()>100*u0 or len(fail)>0.15*M or (len(fail)>0 and np.abs(state(1e-8)[1]).max()>100*u0): collapse=True; return
            x=r/np.where(f>=0,mh.ru(np.where(temp>20,steel(temp),20.)),1.0); j=int(np.argmax(x))
            if x[j]<=1.0: return
            alive[j]=False; fail.append(j)
    def control(steps):
        nonlocal dc,dlock
        if collapse or kind in ('none','passive'): return
        if kind=='lp_lost' and fire_on: return
        f,u,S,fL,fa,r,fat,fac=state(); dead=~alive.copy()
        lost=zoneloss and fire_on and (tdev is None or temp[zone].max()>tdev)
        if lost and (lock or zsense):
            if dlock is None: dlock=dc.copy()
            nodev=np.zeros(M,bool); nodev[zone]=True; nodev&=alive
            if not zsense: dead[zone]=True                   # heated members lose their sensors too
            lo=np.where(dead,0.,-dm0); hi=np.where(dead,0.,dm0)
            if lock: lo=np.where(nodev,dlock,lo); hi=np.where(nodev,dlock,hi)
            else: lo=np.where(nodev,0.,lo); hi=np.where(nodev,0.,hi)
            sig=alive&~dead; Sm=S_model(S)*mask*sig[:,None]; den=((Sm/fa[:,None])**2).sum(0)+1e-12; d0=dc.copy(); dc=np.clip(dc,lo,hi)
            ez=np.ones(M)
            if zerr: ez[zone]=1+zerr*np.random.default_rng(int(e0)).standard_normal(len(zone))
            tz=np.full(M,target)
            if ztarget is not None: tz[zone]=ztarget
            for _ in range(steps):
                ff=(f+S@(dc-d0))*ez; fa2=np.where(ff>=0,fat,fac); rr=np.where(sig,np.abs(ff)/fa2,0.); ov=np.maximum(0,rr-tz)
                g=((ov*np.sign(ff)/fa2)[:,None]*Sm).sum(0); dc=np.clip(dc-0.2*g/den,lo,hi)
            return
        if lost: dead[zone]=True                             # heated members lose sensor and actuator
        dm=np.where(~dead,dm0,0.)
        if kind in ('lp','lp_lost'):
            dc=np.clip(central_lp(f,S,fat,fac,alive&~dead,dm,dc),-dm,dm); return
        if kind=='dmpc':
            # sequential (Gauss-Seidel) DMPC: each member in turn solves an LP over its own elongation with the constraints
            # of all members within two hops, using the latest moves of the others; one sweep = M sequential updates
            d0=dc.copy(); rng=np.random.default_rng(0)
            for sweep in range(max(2,steps//60)):
                for k in rng.permutation(M):
                    if dm[k]<=0: continue
                    ff=f+S@(dc-d0); dc[k]=np.clip(local_lp(ff,S,fat,fac,alive&~dead,dm,dc,[k],k,np.where(NB2[k])[0]),-dm[k],dm[k])
            return
        if kind=='admm':
            dc=np.clip(adm.run(f,S,fa,alive&~dead,dm,dc,max(1,steps//R)),-dm,dm); return   # R = steps per message round
        # gradient law (mask, p=2)
        sig=alive&~dead; Sm=S_model(S)*mask*sig[:,None]; den=((Sm/fa[:,None])**2).sum(0)+1e-12; d0=dc.copy()
        for _ in range(steps):
            ff=f+S@(dc-d0); fa2=np.where(ff>=0,fat,fac); rr=np.where(sig,np.abs(ff)/fa2,0.); ov=np.maximum(0,rr-target)
            g=((ov*np.sign(ff)/fa2)[:,None]*Sm).sum(0); dc=np.clip(dc-0.2*g/den,-dm,dm)
    control(3*win); cascade('impact')
    if collapse: return dict(collapse=True,stage='impact',failed=len(fail))
    fire_on=True
    for th in np.linspace(20,thmax,P['nfire']+1)[1:]:
        temp[zone]=th; control(win); cascade('fire')
        if collapse: return dict(collapse=True,stage='fire',failed=len(fail))
    for th in np.linspace(thmax,20,P['nfire']+1)[1:]:
        temp[zone]=th; control(win); cascade('cooling')
        if collapse: return dict(collapse=True,stage='cooling',failed=len(fail))
    f,u,S,fL,fa,r,fat,fac=state()
    return dict(collapse=False,failed=len(fail),act=float(np.abs(dc).sum()))
def tcr3(*args,**kw):
    t=20; nf=None; imp=None
    for th in mp.GRID:
        a=list(args); a[5]=th; o=simulate3(*a,**kw)
        if o['collapse']:
            if o['stage']=='impact': imp=o['failed']
            break
        t=th; nf=o['failed']
    return t,nf,imp
STRATS={'passive_1.25':dict(kind='passive',alpha=1.25),'passive_1.5':dict(kind='passive',alpha=1.5),'passive_2.0':dict(kind='passive',alpha=2.0),
        'protect_0.75':dict(kind='passive',eta=0.75),'protect_0.5':dict(kind='passive',eta=0.5),
        'lp':dict(kind='lp'),'lp_lost':dict(kind='lp_lost'),'dmpc':dict(kind='dmpc'),
        'admm_eq':dict(kind='admm',R=1),'admm_quarter':dict(kind='admm',R=4),
        '2hop_zoneloss':dict(kind='grad',zoneloss=True),'lp_zoneloss':dict(kind='lp',zoneloss=True)}
if __name__=='__main__':
    name=sys.argv[1]; keys=sys.argv[2].split(',') if len(sys.argv)>2 else list(STRATS)
    T,A,FS,u0,cases=mp.setup(name); NB2=hop_mask(T.NB,2); P=dict(mp.BASE)
    out_p=root/f'data/mhx_{name}.json'; out=json.load(open(out_p)) if out_p.exists() else {}
    for key in keys:
        if key in out: continue
        cfg=dict(STRATS[key]); kind=cfg.pop('kind'); res=[]
        for e0 in cases:
            zone=mp.zone_of(T,e0,P['radius'])
            if kind=='passive' and cfg.get('alpha',1)!=1:   # displacement limit of the strengthened structure
                Aa=A*cfg['alpha']; ua=np.abs(FS.solve(Aa/T.L,np.zeros(T.M))[1]).max()
            else: ua=u0
            res.append(tcr3(T,FS,A,e0,zone,None,ua,kind,P,NB2=NB2,mask=NB2,NB1=hop_mask(T.NB,1),NB3=hop_mask(T.NB,3),**cfg))
        out[key]=res; print(name,key,round(np.mean([r[0] for r in res])),[r[0] for r in res],[r[1] for r in res],flush=True)
        json.dump(out,open(out_p,'w'))
