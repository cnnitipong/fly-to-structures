"""Parametric and case-study extension of the multi-hazard study (impact -> fire -> cooling with cascading failure).
simulate2 generalises multihazard.simulate: fire-zone radius, actuator stroke, control window, heating increments,
target utilisation, load ratio in the fire situation, member slenderness, fraction of actuated members and sensor noise.
The critical temperature is the highest fire temperature of the grid survived with every lower one survived
(20 C when the impact stage already collapses)."""
import sys, json, itertools, numpy as np; from pathlib import Path
from model import Truss, hop_mask; import multihazard as mh
from run_all_helpers import lp_opt
root=Path(__file__).resolve().parent.parent
GRID=[150,200,250,300,350,400,450,500,550,600,650,700]
BASE=dict(radius=1.5,stroke=5.0,win=120,nfire=8,target=0.95,load=1.0,lb=0.5,actfrac=1.0,noise=0.0)
def chi(t,lb):
    lt=lb*np.sqrt(mh.ky(t)/mh.kE(t)); ph=0.5*(1+mh.ALPHA*lt+lt**2); return 1/(ph+np.sqrt(ph**2-lt**2))
def kc(t,lb): return mh.kc(t,lb)
def simulate2(T,FS,A,e0,zone,thmax,mask,p,u0,P,actm,rng):
    M=T.M; alive=np.ones(M,bool); alive[e0]=False; temp=np.full(M,20.); dc=np.zeros(M); dm0=P['stroke']*T.L*actm; fail=[]; collapse=False; stage=None
    win=P['win']; target=P['target']; ctrl=mask is not None
    def state(res=1e-3):
        k=A*mh.kE(temp)/T.L*np.where(alive,1,res); fat=A*mh.ky(temp); fac=A*kc(temp,P['lb']); dth=mh.eth(temp)*T.L*(temp>20)
        f,u,S,fL=FS.solve(k,dc+dth,lam=P['load']); fa=np.where(f>=0,fat,fac); r=np.where(alive,np.abs(f)/fa,0.); return f,u,S,fL,fa,r,fat,fac
    def cascade(st):
        nonlocal collapse,stage
        while True:
            f,u,S,fL,fa,r,fat,fac=state()
            if np.abs(u).max()>100*u0 or len(fail)>0.15*M or (len(fail)>0 and np.abs(state(1e-8)[1]).max()>100*u0): collapse=True; stage=st; return
            x=r/np.where(f>=0,mh.ru(temp),1.0); j=int(np.argmax(x))
            if x[j]<=1.0: return
            alive[j]=False; fail.append(j)
    def control(steps):
        nonlocal dc
        if collapse or not ctrl: return
        f,u,S,fL,fa,r,fat,fac=state(); dm=np.where(alive,dm0,0.); Sm=S*mask; den=((Sm/fa[:,None])**2).sum(0)+1e-12; d0=dc.copy()
        for _ in range(steps):
            ff=f+S@(dc-d0); fs=ff*(1+P['noise']*rng.standard_normal(M)) if P['noise'] else ff
            fa=np.where(fs>=0,fat,fac); rr=np.where(alive,np.abs(fs)/fa,0.); ov=np.where(alive,np.maximum(0,rr-target),0.)
            if p>2 and ov.max()>0: ov=ov*(ov/ov.max())**(p-2)
            g=((ov*np.sign(fs)/fa)[:,None]*Sm).sum(0); dc=np.clip(dc-0.2*g/den,-dm,dm)
    control(3*win); cascade('impact')
    if collapse: return dict(collapse=True,stage='impact',failed=len(fail))
    if P.get('impact_only'): return dict(collapse=False,stage=None,failed=len(fail))
    for th in np.linspace(20,thmax,P['nfire']+1)[1:]:
        temp[zone]=th; control(win); cascade('fire')
        if collapse: return dict(collapse=True,stage='fire',failed=len(fail))
    for th in np.linspace(thmax,20,P['nfire']+1)[1:]:
        temp[zone]=th; control(win); cascade('cooling')
        if collapse: return dict(collapse=True,stage='cooling',failed=len(fail))
    f,u,S,fL,fa,r,fat,fac=state(); fS=f-P['load']*fL
    return dict(collapse=False,failed=len(fail),lam=mh.lam_max(fL,fS,fa,alive)/P['load'] if P['load'] else None,act=float(np.abs(dc).sum()))
def tcr(T,FS,A,e0,zone,mask,p,u0,P,actm,seed=0):
    """scan the grid upwards; returns critical temperature, failures at the impact, failures at the last survived temperature"""
    t=20; imp=None; nf=None
    for th in GRID:
        o=simulate2(T,FS,A,e0,zone,th,mask,p,u0,P,actm,np.random.default_rng(seed))
        if o['collapse']:
            if o['stage']=='impact': imp=o['failed']
            break
        t=th; nf=o['failed']
    return t,nf
def policies(T):
    return {'none':(None,2),'self':(hop_mask(T.NB,0),2),'1hop':(hop_mask(T.NB,1),2),'2hop':(hop_mask(T.NB,2),2),
            'central':(np.ones((T.M,T.M),bool),2),'2hop_brain':(hop_mask(T.NB,2),16)}
def setup(name):
    R=mh.R[name]; T=Truss(tuple(R['shape']),R['load_nodes']); A=np.array(R['A']); FS=mh.Fast(T)
    f0,u,S0,fL0=FS.solve(A/T.L,np.zeros(T.M)); cases=[c['removed'] for c in R['cases'] if c['lp']<=1.0]
    return T,A,FS,np.abs(u).max(),cases
def zone_of(T,e0,radius):
    X=T.nodes; mid=(X[T.el[:,0]]+X[T.el[:,1]])/2; z=np.where(np.linalg.norm(mid-mid[e0],axis=1)<=radius+1e-9)[0]; return z[z!=e0]
SWEEP={'radius':[1.0,1.5,2.0,3.0],'stroke':[2.0,5.0,10.0],'win':[30,120,480],'nfire':[4,8,16],'target':[0.85,0.90,0.95],
       'load':[0.5,0.7,1.0],'lb':[0.2,0.5,1.0],'actfrac':[0.25,0.5,1.0],'noise':[0.0,0.05,0.10]}
if __name__=='__main__':
    name=sys.argv[1]; keys=sys.argv[2].split(',') if len(sys.argv)>2 else list(SWEEP)
    T,A,FS,u0,cases=setup(name); POL=policies(T); out={}
    p=root/f'data/mhp_{name}{sys.argv[3] if len(sys.argv)>3 else ""}.json'
    if p.exists(): out=json.load(open(p))
    for key in keys:
        vals=[float(x) for x in key.split(':')[1].split('|')] if ':' in key else None; key=key.split(':')[0]
        for v in ((vals or SWEEP[key]) if key!='base' else [None]):
            P=dict(BASE)
            if key!='base': P[key]=v
            tag=f'{key}={v}' if key!='base' else 'base'
            if tag in out: continue
            rng=np.random.default_rng(1); actm=(rng.random(T.M)<P['actfrac']).astype(float) if P['actfrac']<1 else np.ones(T.M)
            res={k:[tcr(T,FS,A,e0,zone_of(T,e0,P['radius']),m,pp,u0,P,actm) for e0 in cases] for k,(m,pp) in POL.items()}
            out[tag]=res; print(name,tag,{k:round(np.mean([x[0] for x in r])) for k,r in res.items()},flush=True)
            json.dump(out,open(p,'w'))
