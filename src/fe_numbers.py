"""Numbers of the OpenSees verification quoted in the text (all systems)."""
import json, numpy as np; from pathlib import Path
root=Path(__file__).resolve().parent.parent
import fe_load
FE=fe_load.load()
allv=[v for D in FE.values() for v in D.values()]
d=np.array([v['t_fe']-v['t_lin'] for v in allv])
print('comparisons',len(allv),'within 50',int((np.abs(d)<=50).sum()),'mean diff',round(d.mean(),1),'mean |diff|',round(np.abs(d).mean(),1))
for n,D in FE.items():
    for k in ['none','self','2hop']:
        v=[x for x in D.values() if x['ctrl']==k]
        if v: print(n,k,'n',len(v),'lin',round(np.mean([x['t_lin'] for x in v])),'fe',round(np.mean([x['t_fe'] for x in v])),'within50',sum(abs(x['t_fe']-x['t_lin'])<=50 for x in v),
                    'cases lin',[x['t_lin'] for x in sorted(v,key=lambda q:q['case'])],'fe',[x['t_fe'] for x in sorted(v,key=lambda q:q['case'])],'failed fe',[x['nf_fe'] for x in sorted(v,key=lambda q:q['case'])])
# orderings per case
for a,b in (('2hop','none'),('self','none'),('2hop','self')):
    agree=dis=tie_fe=0; out=[]; wins=ties=losses=0
    for n,D in FE.items():
        cases=sorted({x['case'] for x in D.values()})
        for c in cases:
            g={x['ctrl']:x for x in D.values() if x['case']==c}
            if a in g and b in g:
                dfe=g[a]['t_fe']-g[b]['t_fe']; dl=g[a]['t_lin']-g[b]['t_lin']
                wins+=dfe>0; ties+=dfe==0; losses+=dfe<0; out.append((n,c,dl,dfe))
    dd=np.array([o[3] for o in out]); print(f'{a} vs {b} (FE): n {len(out)} win/tie/loss {wins}/{ties}/{losses} mean diff {dd.mean():.1f}', 'linear-ahead cases:',[(o[0],o[1],o[2],o[3]) for o in out if o[2]>0])
# failed members at the FE critical temperature, controlled
for k in ['self','2hop','none']:
    nf=[v['nf_fe'] for v in allv if v['ctrl']==k and v['nf_fe'] is not None]; print(k,'failed at FE tcr: max',max(nf) if nf else None,'mean',round(np.mean(nf),2) if nf else None)
p=root/'data/fe_impact_B1.json'
if p.exists():
    B=json.load(open(p)); print('B1 impact: FE collapse',sum(v['collapse'] for v in B.values()),'of',len(B),'linear collapse',sum(v['lin_collapse'] for v in B.values()))
