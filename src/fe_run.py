"""FE critical temperatures, searched from the linear prediction: start at the linear critical temperature, step 50 C up
while the FE truss survives, or down while it collapses. Writes data/fe_{name}.json."""
import sys, json, time, numpy as np; from pathlib import Path
import mh_param as mp, fe_verify as F, mh_time as MT
root=Path(__file__).resolve().parent.parent
GRID=mp.GRID
def fe_tcr(name,T,A,e0,zone,pol,t_lin):
    runs={}
    def surv(th):
        if th not in runs: runs[th]=F.run(name,T,A,e0,zone,pol,th)
        return not runs[th]['collapse']
    i=GRID.index(t_lin) if t_lin in GRID else 0
    if surv(GRID[i]):
        while i+1<len(GRID) and surv(GRID[i+1]): i+=1
        t=GRID[i]
    else:
        while i-1>=0 and not surv(GRID[i-1]): i-=1
        t=GRID[i-1] if i-1>=0 else 20
    last=runs.get(t); return t,(last['failed'] if last else None),{str(k):dict(collapse=v['collapse'],stage=v['stage'],failed=v['failed'],peak=round(v['peak'],3)) for k,v in runs.items()}
if __name__=='__main__':
    name=sys.argv[1]; keys=sys.argv[2].split(',') if len(sys.argv)>2 else ['2hop','self','none']
    sel=[int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else None
    T,A,FS,u0,cases=MT.setup_any(name); P=F.pols(T)
    if name in ('T1','T2','T3'):     # start of the search: critical temperature of the linear model (uniform fire, base settings)
        d=json.load(open(root/f'data/mh_{name}.json')); lin={}
        for k in ['none','self','2hop']:
            lin[k]=[]
            for c in d['cases']:
                if not (c['lp'] is not None and c['lp']<=1): continue
                tc=20
                for g in GRID:
                    v=c.get(f'{k}_{g}')
                    if v is None or v['collapse']: break
                    tc=g
                lin[k].append((tc,None))
    else:
        cs=[c for c in json.load(open(root/f'data/mhc_{name}.json'))['cases'] if 'tcr' in c]; lin={k:[c['tcr'][k] for c in cs] for k in cs[0]['tcr']}
    import os; p=root/f'data/fe_{name}{os.environ.get("FE_SUF","")}.json'; res=json.load(open(p)) if p.exists() else {}
    for ci,e0 in enumerate(cases):
        if sel is not None and ci not in sel: continue
        for k in keys:
            key=f'{e0}_{k}'
            if key in res: continue
            t0=time.time(); tl=lin[k][ci][0]
            t,nf,runs=fe_tcr(name,T,A,e0,mp.zone_of(T,e0,1.5),P[k],tl)
            res[key]=dict(case=ci,e0=int(e0),ctrl=k,t_start=tl,t_fe=t,nf_fe=nf,runs=runs)
            json.dump(res,open(p,'w'),indent=1); print(name,key,'linear',tl,'FE',t,'failed',nf,round(time.time()-t0),'s',flush=True)
