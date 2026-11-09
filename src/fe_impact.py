"""Impact stage only, OpenSees model, for every impact case of a structure (used for B1, whose cases all collapse at the impact
in the linear model): python3 fe_impact.py NAME -> data/fe_impact_NAME.json"""
import sys, json, numpy as np; from pathlib import Path
import fe_verify as F, mh_cases as C, mh_param as mp
root=Path(__file__).resolve().parent.parent; name=sys.argv[1]
S=json.load(open(root/f'data/mhc_{name}.json')); T=C.STRUCT[name](); A=np.array(S['A']); P=F.pols(T); out={}
for c in S['cases']:
    e0=c['removed']; zone=mp.zone_of(T,e0,1.5)
    for k in ['none','self','2hop']:
        o=F.run(name,T,A,e0,zone,P[k],150.0,impact_only=True); out[f'{e0}_{k}']=dict(e0=e0,ctrl=k,collapse=o['collapse'],stage=o['stage'],failed=o['failed'],
              lin_collapse=c['impact'][k]['collapse'],lin_failed=c['impact'][k]['failed'])
        print(name,e0,k,out[f'{e0}_{k}'],flush=True); json.dump(out,open(root/f'data/fe_impact_{name}.json','w'),indent=1)
