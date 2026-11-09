"""Robustness of the conclusions to the failure model (revision): tension rupture ratio r_u (1.32, 1.15, 1.0), post-buckling
residual force (0 or 30 percent of the buckling capacity) and collapse threshold (15 or 30 percent of the members failed);
base uniform-zone fire of the main study, critical temperature on the grid 300-700 C."""
import sys, json, numpy as np; from pathlib import Path
import multihazard as mh, mh_param as mp, mh_time as MT
root=Path(__file__).resolve().parent.parent
VAR={'base':dict(),'ru_1.15':dict(RU=1.15),'ru_1.0':dict(RU=1.0),'resid_0.3':dict(resid=0.3),'collapse_0.3':dict(cfrac=0.30),'kc_en':dict(kcf=mh.kc_en)}
def hist_uniform(th,nz): return np.array([np.full(nz,t) for t in list(np.linspace(20,th,9)[1:])+list(np.linspace(th,20,9)[1:])])
def tcr(T,FS,A,e0,zone,u0,pol,kw):
    t=20; nf=None
    for th in mp.GRID:
        o=MT.simulate_t(T,FS,A,e0,zone,hist_uniform(th,len(zone)),u0,pol,1.0,**kw)
        if o['collapse']: break
        t=th; nf=o['failed']
    return t,nf
if __name__=='__main__':
    name=sys.argv[1]; T,A,FS,u0,cases=MT.setup_any(name); P=MT.policies_t(T); pols=['none','self','2hop','central']
    p=root/f'data/mhr_{name}.json'; out=json.load(open(p)) if p.exists() else {}
    for v,kw in VAR.items():
        if v in out: continue
        out[v]={k:[tcr(T,FS,A,e0,mp.zone_of(T,e0,1.5),u0,P[k],kw) for e0 in cases] for k in pols}
        json.dump(out,open(p,'w')); print(name,v,{k:round(np.mean([x[0] for x in r])) for k,r in out[v].items()},{k:[x[1] for x in r] for k,r in out[v].items() if k in ('none','2hop')},flush=True)
