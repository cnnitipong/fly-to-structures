import json, numpy as np; from model import Truss, hop_mask; from minimax import ctrl, R, root
out={}; 
for n in ['T1','T2']:
    r=R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); dm=5.0*T.L
    masks={'1hop':hop_mask(T.NB,1),'2hop':hop_mask(T.NB,2),'central':np.ones((T.M,T.M),bool)}; out[n]=[]
    for c in r['cases']:
        if not (0.9<c['lp']<1.5): continue
        e=c['removed']; Ad=A.copy(); Ad[e]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); S=T.sens(Ad); row={'removed':e,'lp':c['lp']}
        for mk,m in masks.items():
            for p in (2,8,16):
                for st in (600,3000):
                    o=ctrl(fd,S,Ad,act,m,dm,p=p,ref='global',steps=st); row[f'{mk}_p{p}_s{st}']=(o['final'],o['act'])
                if mk!='central':
                    o=ctrl(fd,S,Ad,act,m,dm,p=p,ref='local',steps=3000); row[f'{mk}_p{p}_local']=(o['final'],o['act'])
        out[n].append(row); print(n,e,round(c['lp'],3),{k:round(v[0],3) for k,v in row.items() if isinstance(v,tuple)},flush=True)
json.dump(out,open(root/'data/minimax2.json','w'))
