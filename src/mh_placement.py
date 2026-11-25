"""Targeted actuator placement against the random partial actuation of the parametric study (uniform fire, T1 and T2).
One layout per structure, chosen before the impact, at the same number of actuators as the random layouts:
  'loadpath'  members within one joint of the twelve most loaded members of the intact truss (the candidate losses),
              topped up or trimmed by utilisation;
  'sens'      members with the largest influence sum_j |S_jk| / N_Rd,j of their actuator on the intact truss;
  'random_s'  further random layouts (seeds 2 and 3) to show the spread of the random case (seed 1 is in mhp_*.json).
Writes data/mhpl_<name>.json."""
import sys, json, numpy as np; from pathlib import Path
import mh_param as MP; import multihazard as mh
root=Path(__file__).resolve().parent.parent

def layouts(T,A,FS,n):
    k=A/T.L; f,u,S,fL=FS.solve(k,np.zeros(T.M))
    fa=np.where(f>=0,A*mh.ky(np.full(T.M,20.)),A*MP.kc(np.full(T.M,20.),MP.BASE['lb'])); r=np.abs(f)/fa
    top=np.argsort(-r)[:12]; near=set(top.tolist())
    for j in top: near|=set(np.where(T.NB[j])[0].tolist())
    near=sorted(near,key=lambda j:-r[j]); rest=[j for j in np.argsort(-r) if j not in near]
    lp=(near+rest)[:n]
    infl=(np.abs(S)/fa[:,None]).sum(0); sens=np.argsort(-infl)[:n]
    out={}
    for nm,idx in (('loadpath',lp),('sens',sens)):
        m=np.zeros(T.M); m[list(idx)]=1; out[nm]=m
    for s in (2,3):
        m=np.zeros(T.M); m[np.random.default_rng(s).permutation(T.M)[:n]]=1; out[f'random{s}']=m
    return out,len(set(top.tolist())|set(np.where(T.NB[top].any(0))[0].tolist()))

if __name__=='__main__':
    name=sys.argv[1]; fracs=[0.25,0.5]
    T,A,FS,u0,cases=MP.setup(name); POL=MP.policies(T); P=dict(MP.BASE)
    p=root/f'data/mhpl_{name}.json'; out=json.load(open(p)) if p.exists() else {}
    for fr in fracs:
        n=int((np.random.default_rng(1).random(T.M)<fr).sum())   # same count as the random layout of mh_param
        L,nnear=layouts(T,A,FS,n); out.setdefault('meta',{})[str(fr)]=dict(n=n,M=T.M,loadpath_zone=nnear)
        for lay,actm in L.items():
            for pol in ('self','2hop'):
                tag=f'{fr}_{lay}_{pol}'
                if tag in out: continue
                m,pp=POL[pol]
                out[tag]=[MP.tcr(T,FS,A,e0,MP.zone_of(T,e0,P['radius']),m,pp,u0,P,actm) for e0 in cases]
                print(name,tag,round(np.mean([x[0] for x in out[tag]])),flush=True); json.dump(out,open(p,'w'))
