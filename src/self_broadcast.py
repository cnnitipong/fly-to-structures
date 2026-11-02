"""Self-only control with the brain broadcast (p = 16) on the six hard cases, stored for the manuscript."""
import json,numpy as np; from model import Truss,hop_mask; from minimax import ctrl,R,root
sel={'T1':[1,14,27],'T2':[16,33,50]}; out=[]
for n,es in sel.items():
    r=R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); dm=5.0*T.L; m0=hop_mask(T.NB,0)
    for c in r['cases']:
        if c['removed'] not in es: continue
        e=c['removed']; Ad=A.copy(); Ad[e]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); S=T.sens(Ad); o=ctrl(fd,S,Ad,act,m0,dm,p=16,steps=600)
        out.append({'truss':n,'removed':e,'lp':c['lp'],'self_p2':c['self']['final'],'self_p16':o['final'],'act_p2':c['self']['act'],'act_p16':o['act']})
g2=np.mean([x['self_p2']-x['lp'] for x in out]); g16=np.mean([x['self_p16']-x['lp'] for x in out])
json.dump({'cases':out,'gap_p2':g2,'gap_p16':g16},open(root/'data/self_broadcast.json','w'),indent=1); print(round(g2,3),round(g16,3))
