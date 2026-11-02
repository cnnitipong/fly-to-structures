"""Brain-broadcast reweighting (Lawson-type IRLS towards the minimax/LP solution).
Each member's overload signal is weighted by (e_j / e_ref)^(p-2): with e_ref the GLOBAL largest overload, broadcast by one
'descending' channel after one 'ascending' report per member (whole-CNS brain-VNC hierarchy), or with e_ref the largest
overload a member hears locally (no brain)."""
import json, numpy as np; from pathlib import Path; from model import Truss, hop_mask
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json'))
def ctrl(fd,S,Ad,act,mask,dm,p=2,ref='global',steps=1500,gain=0.2,target=0.95):
    M=len(fd); fa=Ad; delta=np.zeros(M); Sm=S*mask; den=((Sm/fa[:,None])**2).sum(0)+1e-12; hist=[]; B=mask.astype(float)
    for t in range(steps):
        f=fd+S@delta; r=np.where(act,np.abs(f)/fa,0.); hist.append(r.max())
        ov=np.where(act,np.maximum(0,r-target),0.)
        if p>2 and ov.max()>0:
            if ref=='global': w=(ov/ov.max())**(p-2); e=ov*w*np.sign(f)/fa; g=(e[:,None]*Sm).sum(0)
            else:                                   # local reference: member k normalises by the largest overload it hears
                loc=(ov[:,None]*B).max(0)+1e-15; Wn=(ov[:,None]/loc[None,:])**(p-2); g=((ov*np.sign(f)/fa)[:,None]*Wn*Sm).sum(0)
        else: e=ov*np.sign(f)/fa; g=(e[:,None]*Sm).sum(0)
        delta=np.clip(delta-gain*g/den,-dm,dm)
    r=np.where(act,np.abs(fd+S@delta)/fa,0.); hist=np.array(hist)
    return dict(final=float(r.max()),act=float(np.abs(delta).sum()),conv=int(np.argmax(hist<=1.0)) if (hist<=1.0).any() else None,hist=hist[::10].tolist())
if __name__=='__main__':
    out={}
    for n in ['T1','T2']:
        r=R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); dm=5.0*T.L
        masks={'1hop':hop_mask(T.NB,1),'2hop':hop_mask(T.NB,2),'central':np.ones((T.M,T.M),bool)}; out[n]=[]
        for c in r['cases']:
            e=c['removed']; Ad=A.copy(); Ad[e]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); S=T.sens(Ad); row={'removed':e,'lp':c['lp'],'r0':c['r0']}
            for mk,m in masks.items():
                for p in (2,4,8):
                    refs=['global'] if p==2 else ['global','local']
                    for rf in refs:
                        if mk=='central' and rf=='local': continue
                        o=ctrl(fd,S,Ad,act,m,dm,p=p,ref=rf); row[f'{mk}_p{p}_{rf}']=o
            out[n].append(row)
            s=' '.join(f"{k.replace('_global','g').replace('_local','l')}={v['final']:.3f}" for k,v in row.items() if isinstance(v,dict))
            print(n,e,'lp=%.3f'%c['lp'],s,flush=True)
    json.dump(out,open(root/'data/minimax.json','w'))
