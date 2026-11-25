"""Load the OpenSees critical temperatures of every system (all result files fe_<name>*.json, including the per-case files
fe_<name>_c<i>.json) and attach the critical temperature of the linear model to each run."""
import json, re; from pathlib import Path
root=Path(__file__).resolve().parent.parent
SYSTEMS=['T1','T2','F1']   # planar systems; the spatial model (T3, R1) does not converge beyond about 180 C (data/_fe3d_unconverged)
def lin(n):
    if n in ('T1','T2','T3'):
        d=json.load(open(root/f'data/mhp_{n}.json')); d=d.get('base',d.get('radius=1.5')); return {k:[x[0] for x in v] for k,v in d.items()}
    cs=[c for c in json.load(open(root/f'data/mhc_{n}.json'))['cases'] if 'tcr' in c]; return {k:[c['tcr'][k][0] for c in cs] for k in cs[0]['tcr']}
def load(systems=SYSTEMS):
    FE={}
    for n in systems:
        D={}
        for p in sorted((root/'data').glob(f'fe_{n}*.json')):
            if re.fullmatch(rf'fe_{n}(_[a-z]|_c\d+)?\.json',p.name): D.update(json.load(open(p)))
        if not D: continue
        L=lin(n)
        for v in D.values(): v['t_lin']=L[v['ctrl']][v['case']]
        FE[n]=D
    return FE
