"""Model error in the control law: the members use a stale sensitivity matrix (intact, or updated only for the lost member
at 20 C) while the truss responds with the exact damaged and heated one. Recoverable/fire cases of T1, T2, T3, R1, F1 under
the uniform fire. Writes data/mhs_<name>.json; run: python src/mh_smodel.py T1"""
import sys,json,pathlib,numpy as np
here=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(here)); root=here.parent
import mh_compare as mc, mh_param as mp
from model import hop_mask
V={'2hop_exact':dict(smodel='exact'),'2hop_impact':dict(smodel='impact'),'2hop_intact':dict(smodel='intact'),
   'self_intact':dict(smodel='intact',hops=0),'central_intact':dict(smodel='intact',central=True)}
if __name__=='__main__':
    name=sys.argv[1]
    if name in ('R1','F1'):
        import mh_cases; d=json.load(open(root/f'data/mhc_{name}.json')); T=mh_cases.STRUCT[name](); A=np.array(d['A']); FS=T.FS
        u0=np.abs(FS.solve(A/T.L,np.zeros(T.M))[1]).max(); cases=[c['removed'] for c in d['cases'] if 'tcr' in c]
    else: T,A,FS,u0,cases=mp.setup(name)
    NB2=hop_mask(T.NB,2); ALL=np.ones((T.M,T.M),bool); EYE=np.eye(T.M,dtype=bool); P=dict(mp.BASE)
    out_p=root/f'data/mhs_{name}.json'; out=json.load(open(out_p)) if out_p.exists() else {}; out['cases']=[int(c) for c in cases]
    for key,cfg0 in V.items():
        if key in out: continue
        cfg=dict(cfg0); mask=ALL if cfg.pop('central',False) else (EYE if cfg.pop('hops',2)==0 else NB2); res=[]
        for e0 in cases:
            zone=mp.zone_of(T,e0,P['radius'])
            t,nf,imp=mc.tcr3(T,FS,A,e0,zone,None,u0,'grad',P,NB2=NB2,mask=mask,**cfg); res.append([t,nf,imp])
        out[key]=res; print(name,key,round(np.mean([r[0] for r in res])),[r[0] for r in res],flush=True)
        json.dump(out,open(out_p,'w'))
