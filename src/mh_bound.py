"""Ideal bound for the multi-hazard study: for each recoverable case and fire temperature, the smallest peak ratio any
controller could reach (LP over the actuator elongations, asymmetric tension/compression capacities, stroke limits),
with no member failure except the impact: the ratio is taken against the rupture limit r_u f_y in tension and the
buckling capacity in compression, so a value <= 1 means that no member fails. Also ablations on T2: fire with strength/stiffness loss only, thermal strain only."""
import json, numpy as np; from pathlib import Path; from scipy.optimize import linprog
from model import Truss, hop_mask; import multihazard as mh
root=Path(__file__).resolve().parent.parent
def lp_peak(f,S,fat,fac,alive,dm):
    M=len(f); idx=np.where(alive)[0]; c=np.zeros(M+1); c[-1]=1; Au=[]; bu=[]
    for j in idx:
        r=np.zeros(M+1); r[:M]=S[j]; r[-1]=-fat[j]; Au.append(r); bu.append(-f[j])
        r=np.zeros(M+1); r[:M]=-S[j]; r[-1]=-fac[j]; Au.append(r); bu.append(f[j])
    res=linprog(c,A_ub=np.array(Au),b_ub=np.array(bu),bounds=[(-d,d) for d in dm]+[(0,None)],method='highs')
    return float(res.x[-1]) if res.success else None
TH=[150,200,250,300,350,400,450,500,550,600,650,700]; out={}
for n in ['T1','T2','T3']:
    r=mh.R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); FS=mh.Fast(T); X=T.nodes; mid=(X[T.el[:,0]]+X[T.el[:,1]])/2
    D=json.load(open(root/f'data/mh_{n}.json')); out[n]=[]
    for c in D['cases']:
        if c['lp']>1.0: continue
        e0=c['removed']; zone=np.array(c['zone']); alive=np.ones(T.M,bool); alive[e0]=False; row=dict(removed=e0,lp=c['lp'],t={})
        for th in TH:
            for mode in (['full','strength','thermal'] if n=='T2' else ['full']):
                temp=np.full(T.M,20.); temp[zone]=th
                tk=temp if mode!='thermal' else np.full(T.M,20.); tt=temp if mode!='strength' else np.full(T.M,20.)
                k=A*mh.kE(tk)/T.L*np.where(alive,1,1e-3); fat=A*mh.ky(tk); fac=A*mh.kc(tk); dth=mh.eth(tt)*T.L*(tt>20)
                f,u,S,fL=FS.solve(k,dth); row['t'][f'{mode}_{th}']=lp_peak(f,S,mh.ru(tk)*fat,fac,alive,np.where(alive,5.0*T.L,0.))
                if mode=='full': fa=np.where(f>=0,mh.ru(tk)*fat,fac); row['t'][f'nocontrol_{th}']=float((np.abs(f)/fa)[alive].max())
        out[n].append(row); print(n,e0,{k:round(v,2) for k,v in row['t'].items() if k.startswith('full') or k.startswith('noc')},flush=True)
json.dump(out,open(root/'data/mh_bound.json','w'))
