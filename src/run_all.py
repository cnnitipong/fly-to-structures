import numpy as np, json, time; from pathlib import Path; from model import *; from scipy.optimize import linprog
out=Path(__file__).resolve().parent.parent/'data'; out.mkdir(exist_ok=True)
def lp_opt(fd,S,Ad,act,dm):
    """true centralised optimum: min peak ratio t subject to |f_d+S delta| <= t A sigma_a and |delta| <= stroke (linear programme)."""
    M=len(fd); idx=np.where(act)[0]; c=np.zeros(M+1); c[-1]=1; Aub=[]; bub=[]
    for j in idx:
        row=np.zeros(M+1); row[:M]=S[j]; row[-1]=-Ad[j]; Aub.append(row); bub.append(-fd[j])
        row=np.zeros(M+1); row[:M]=-S[j]; row[-1]=-Ad[j]; Aub.append(row); bub.append(fd[j])
    res=linprog(c,A_ub=np.array(Aub),b_ub=np.array(bub),bounds=[(-d,d) for d in dm]+[(0,None)],method='highs')
    return float(res.x[-1]) if res.success else None
def size(T,util=0.8,amin=0.25,it=8):
    """fully stressed sizing: every member at util of the allowable stress (=1), minimum area amin x largest."""
    A=np.ones(T.M)
    for _ in range(it):
        f=T.forces(A); A=np.maximum(np.abs(f)/util,amin*np.abs(f).max()/util)
    return A
def tip_nodes(T):  # nodes at max x, min z (bottom tip)
    X=T.nodes; return [n for n in range(T.N) if X[n,0]==X[:,0].max() and X[n,-1]==0]
cfg={'T1':dict(shape=(7,4)),'T2':dict(shape=(13,5)),'T3':dict(shape=(7,3,3))}
R={}; t0=time.time()
for name,c in cfg.items():
    T=Truss(c['shape'],[]); T=Truss(c['shape'],tip_nodes(T)); A=size(T)
    f0=T.forces(A); SA=1.0; rng=np.random.default_rng(0); DM=5.0*T.L   # stroke = five yield elongations
    masks={'self':hop_mask(T.NB,0),'1hop':hop_mask(T.NB,1),'2hop':hop_mask(T.NB,2),'central':np.ones((T.M,T.M),bool)}
    links={k:int(m.sum()-T.M) for k,m in masks.items()}
    order=np.argsort(-np.abs(f0)); top=[]; seen=set(); X=T.nodes; ymax=X[:,1].max()
    def gkey(e):
        p=[tuple(X[n]) for n in T.el[e]]; q=[(c[0],ymax-c[1])+tuple(c[2:]) for c in p]   # mirror in y
        return min(tuple(sorted(p)),tuple(sorted(q)))
    for e in order:
        key=gkey(e)
        if key not in seen: seen.add(key); top.append(int(e))
        if len(top)==12: break
    top=np.array(top); cases=[]
    for e in top:
        A_d=A.copy(); A_d[e]=1e-3*A[e]; act=A_d>1e-2*A; f_d=T.forces(A_d); r0=float((np.abs(f_d)/(A_d*SA))[act].max())
        if r0<=1.0: continue
        S=T.sens(A_d); row={'removed':int(e),'r0':r0}
        for k,m in masks.items(): row[k]=control(f_d,S,A_d,SA,m,active=act,dmax=DM)
        row['lp']=lp_opt(f_d,S,A_d*SA,act,DM)
        if name=='T2':
            for nz in (0.05,0.10): row[f'1hop_noise{nz}']=control(f_d,S,A_d,SA,masks['1hop'],noise=nz,rng=rng,active=act,dmax=DM)
            for dp in (0.2,0.5): row[f'1hop_drop{dp}']=control(f_d,S,A_d,SA,masks['1hop'],dropout=dp,rng=rng,active=act,dmax=DM)
        cases.append(row)
    # severity: two members removed (T2 and T3)
    sev=[]
    if name in ('T2','T3'):
        import itertools; pairs=list(itertools.combinations(top.tolist(),2)); rng.shuffle(pairs)   # distinct pairs only
        for e1,e2 in pairs:
            if len(sev)==8: break
            A_d=A.copy(); A_d[[e1,e2]]=1e-3*A[[e1,e2]]; act=A_d>1e-2*A; f_d=T.forces(A_d); S=T.sens(A_d)
            row={'removed':[int(e1),int(e2)],'r0':float((np.abs(f_d)/(A_d*SA))[act].max())}
            if row['r0']<=1.0: continue
            for k,m in masks.items(): row[k]=control(f_d,S,A_d,SA,m,active=act,dmax=DM)
            row['lp']=lp_opt(f_d,S,A_d*SA,act,DM); sev.append(row)
    R[name]=dict(shape=c['shape'],N=T.N,M=T.M,links=links,SA=float(SA),A=A.tolist(),mass=float((A*T.L).sum()),nodes=T.nodes.tolist(),el=T.el.tolist(),
                 f0=f0.tolist(),load_nodes=tip_nodes(T),cases=cases,severity=sev)
    print(name,T.N,'nodes',T.M,'members',len(cases),'cases',f'{time.time()-t0:.0f}s')
json.dump(R,open(out/'results.json','w'))
# summary table
def summ(cases,keys):
    for k in keys:
        fin=[c[k]['final'] for c in cases]; cv=[c[k]['conv'] for c in cases]; ok=[x is not None for x in cv]
        act=[c[k]['act'] for c in cases]
        print(f"  {k:14s} final {np.mean(fin):.3f} max {np.max(fin):.3f} solved {np.mean(ok):.2f} steps {np.median([x for x in cv if x is not None]) if any(ok) else '-'} act {np.mean(act):.2f}")
for name,r in R.items():
    print(name,'links',r['links'],'mean r0',np.mean([c['r0'] for c in r['cases']]).round(2),'LP optimum mean',np.round(np.mean([c['lp'] for c in r['cases']]),3),'max',np.round(np.max([c['lp'] for c in r['cases']]),3))
    summ(r['cases'],['self','1hop','2hop','central']+(['1hop_noise0.05','1hop_noise0.1','1hop_drop0.2','1hop_drop0.5'] if name=='T2' else []))
    if r['severity']: print(' two members removed, mean r0',np.mean([c['r0'] for c in r['severity']]).round(2)); summ(r['severity'],['self','1hop','2hop','central'])
