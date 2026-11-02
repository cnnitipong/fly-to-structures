"""Communication-radius sweep: hops 0..5 and centralised on the hard (LP optimum > 0.9) single-member cases of T1 and T2."""
import json, numpy as np; from pathlib import Path; from model import Truss, hop_mask, control
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json')); out={}
for n in ['T1','T2']:
    r=R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); DM=5.0*T.L
    masks={h:hop_mask(T.NB,h) for h in range(6)}; masks['central']=np.ones((T.M,T.M),bool)
    out[n]={'links_per_member':{str(h):float((m.sum()-T.M)/T.M) for h,m in masks.items()},'cases':[]}
    for c in r['cases']:
        if c['lp']<=0.9: continue
        e=c['removed']; Ad=A.copy(); Ad[e]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); S=T.sens(Ad)
        row={'removed':e,'lp':c['lp'],'r0':c['r0']}
        for h,m in masks.items():
            o=control(fd,S,Ad,1.0,m,active=act,dmax=DM); row[str(h)]={'final':o['final'],'act':o['act'],'conv':o['conv']}
        out[n]['cases'].append(row); print(n,e,round(c['lp'],3),[round(row[str(h)]['final'],3) for h in masks])
json.dump(out,open(root/'data/hop_sweep.json','w'),indent=1)
