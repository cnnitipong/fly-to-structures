"""What a wrong location of the damage does to a model-based central controller in the fire. The online LP re-solves
ROUNDS times per window on measured forces with a model that has the right member removed, no member removed (damage missed)
or the wrong member removed (the one whose loss looks most alike). The two-hop law uses the intact matrix and no diagnosis.
The truss always responds with the exact matrix. python mh_diagnosis.py T1 [workers]"""
import os; [os.environ.setdefault(k,'1') for k in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS')]
import sys, json, numpy as np; from concurrent.futures import ProcessPoolExecutor
import multihazard as mh, mh_param as mp, mh_compare as mc; from model import hop_mask
root=mc.root; ROUNDS=4; ONCE=('T1','T2','F1')      # a single move per window is also run on these systems
def setup(name):
    if name in ('R1','F1'):
        import mh_cases; d=json.load(open(root/f'data/mhc_{name}.json')); T=mh_cases.STRUCT[name](); A=np.array(d['A']); FS=T.FS
        return T,A,FS,np.abs(FS.solve(A/T.L,np.zeros(T.M))[1]).max(),[c['removed'] for c in d['cases'] if 'tcr' in c]
    return mp.setup(name)
def lookalike(T,A,FS,e0):
    S=FS.solve(A/T.L,np.zeros(T.M))[2]; J=np.delete(S,e0,0); n=np.linalg.norm(J,axis=0)+1e-15; c=np.abs(J.T@J[:,e0])/n/n[e0]; c[e0]=-1; return int(np.argmax(c))
def run(T,A,FS,u0,e0,zone,thmax,mode,rounds,w,gain=1.0):
    P=mp.BASE; M=T.M; alive=np.ones(M,bool); alive[e0]=False; temp=np.full(M,20.); dc=np.zeros(M); dm0=P['stroke']*T.L; fail=[]
    gone={'right':[e0],'missed':[],'wrong':[w]}.get(mode)
    def state(res=1e-3):
        k=A*mh.kE(temp)/T.L*np.where(alive,1,res); fat=A*mh.ky(temp); fac=A*mp.kc(temp,P['lb'])
        f,u,S,_=FS.solve(k,dc+mh.eth(temp)*T.L*(temp>20)); return f,u,S,fat,fac
    def cascade():
        while True:
            f,u,S,fat,fac=state()
            if np.abs(u).max()>100*u0 or len(fail)>0.15*M or (fail and np.abs(state(1e-8)[1]).max()>100*u0): return True
            x=np.where(alive,np.abs(f)/np.where(f>=0,fat*mh.ru(temp),fac),0.); j=int(np.argmax(x))
            if x[j]<=1.0: return False
            alive[j]=False; fail.append(j)
    def control():
        nonlocal dc
        for _ in range(rounds):
            f,u,S,fat,fac=state(); bel=np.ones(M,bool); bel[gone]=False; bel[fail]=False      # later failures are seen by everyone
            Sm=FS.solve(A*mh.kE(temp)/T.L*np.where(bel,1,1e-3),np.zeros(M))[2]; dm=np.where(bel,dm0,0.)
            f=np.where(alive,f,0.); new=np.clip(mc.central_lp(f,Sm,fat,fac,bel,dm,dc),-dm,dm); dc=np.where(alive,dc+gain*(new-dc),0.)
    control(); 
    if cascade(): return 'impact',len(fail)
    for st,seq in (('fire',np.linspace(20,thmax,9)[1:]),('cooling',np.linspace(thmax,20,9)[1:])):
        for th in seq:
            temp[zone]=th; control()
            if cascade(): return st,len(fail)
    return None,len(fail)
def case(a):
    ck=root/f'data/_mhg_{a[0]}_{a[1]}.json'                 # finished cases are kept, so that a stopped run can resume
    if ck.exists(): return json.load(open(ck))
    out=_case(a); json.dump(out,open(ck,'w')); return out
def _case(a):
    name,e0=a; T,A,FS,u0,_=setup(name); zone=mp.zone_of(T,e0,1.5); w=lookalike(T,A,FS,e0); out=dict(case=int(e0),wrong=w,shares_joint=bool(set(T.el[w])&set(T.el[e0])))
    for mode in ('right','missed','wrong'):
        for rd in ((1,ROUNDS) if name in ONCE else ((1,) if mode=='right' else (ROUNDS,))):   # with the right model a second solution changes nothing
            t=20; nf=None
            for th in mp.GRID:
                st,n=run(T,A,FS,u0,e0,zone,th,mode,rd,w)
                if st: nf_last=[st,n]; break
                t=th; nf=n
            else: nf_last=None
            out[f'{mode}_{rd}']=[t,nf,nf_last]
    return out
if __name__=='__main__':
    name=sys.argv[1]; T,A,FS,u0,cases=setup(name); 
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv)>2 else 3) as ex: res=list(ex.map(case,[(name,int(e)) for e in cases]))
    json.dump(res,open(root/f'data/mhg_{name}.json','w')); [(root/f'data/_mhg_{name}_{e}.json').unlink() for e in cases]
    for r in res: print(name,r)
    print(name,{k:float(np.mean([r[k][0] for r in res])) for k in res[0] if '_' in k and k!='shares_joint'})
