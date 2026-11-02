"""Generalisation study: other load positions on T2, masks x reweighting exponent, compared with the LP optimum."""
import sys, json, numpy as np; from pathlib import Path; from model import Truss, hop_mask; from minimax import ctrl
from run_all_helpers import size, lp_opt
root=Path(__file__).resolve().parent.parent
LOADS={'uniform':lambda T:[n for n in range(T.N) if T.nodes[n,0]>0],
       'mid_bottom':lambda T:[n for n in range(T.N) if T.nodes[n,0]==6 and T.nodes[n,1]==0],
       'three_bottom':lambda T:[n for n in range(T.N) if T.nodes[n,0] in (4,8,12) and T.nodes[n,1]==0]}
name=sys.argv[1]; T0=Truss((13,5),[]); T=Truss((13,5),LOADS[name](T0)); A=size(T); f0=T.forces(A); dm=5.0*T.L
masks={'self':hop_mask(T.NB,0),'1hop':hop_mask(T.NB,1),'2hop':hop_mask(T.NB,2),'central':np.ones((T.M,T.M),bool)}
X=T.nodes; seen=set(); top=[]
for e in np.argsort(-np.abs(f0)):
    key=tuple(sorted(tuple(X[n]) for n in T.el[e]))
    if key in seen: continue
    seen.add(key); top.append(int(e))
    if len(top)==12: break
out=[]
for e in top:
    Ad=A.copy(); Ad[e]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); r0=float((np.abs(fd)/Ad)[act].max())
    if r0<=1.0: continue
    S=T.sens(Ad); row={'removed':e,'r0':r0,'lp':lp_opt(fd,S,Ad,act,dm)}
    for k,m in masks.items():
        for p in (2,16): o=ctrl(fd,S,Ad,act,m,dm,p=p,steps=600); row[f'{k}_p{p}']=[o['final'],o['act']]
    out.append(row); print(name,e,'r0 %.2f lp %.3f'%(r0,row['lp']),{k:round(v[0],3) for k,v in row.items() if isinstance(v,list)},flush=True)
json.dump(out,open(root/f'data/gen_{name}.json','w'))
