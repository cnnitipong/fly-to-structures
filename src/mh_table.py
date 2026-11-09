"""LaTeX body of the multi-hazard table -> tex/table_mh.tex, and prose numbers."""
import json, numpy as np; from pathlib import Path
root=Path(__file__).resolve().parent.parent; SM=json.load(open(root/'data/mh_summary.json'))
lab={'none':'no control','self':'self-only','1hop':'1-hop','2hop':'2-hop','central':'centralised','2hop_brain':'2-hop + brain'}
MP={n:json.load(open(root/f'data/mhp_{n}.json')) for n in ['T1','T2','T3']}
TB=lambda n:MP[n].get('base',MP[n].get('radius=1.5'))
rows=[]
for n in ['T1','T2','T3']:
    S=SM[n]; D=json.load(open(root/f'data/mh_{n}.json')); L0=D['lam_intact']; rec=[c for c in D['cases'] if c['lp']<=1]
    for i,k in enumerate(lab):
        im=S['impact'][k]; lam=[len(c[f'{k}_300']['failed']) for c in rec if not c[f'{k}_300']['collapse']]
        head=f"{n} ({S['ncases']}/{S['nrec']})" if i==0 else ''
        rows.append(f"{head} & {lab[k]} & {im['failed']:.1f} & {100*im['collapse']:.0f} & "+' & '.join(f"{S[k]['survival'][str(t)]*S['nrec']:.0f}" for t in (250,300,350))+f" & {np.mean([x[0] for x in TB(n)[k]]):.0f} & {np.mean(lam) if lam else float('nan'):.1f} \\\\")
    rows.append(f" & ideal (LP) & -- & -- & "+' & '.join(f"{sum(1 for x in S['ideal_tcr'] if x>=t)}" for t in (250,300,350))+f" & {S['ideal_tcr_mean']:.0f} & -- \\\\"); rows.append('\\midrule')
open(root/'tex/table_mh.tex','w').write('\n'.join(rows[:-1]).replace('nan','--')+'\n\\bottomrule\n')
print(open(root/'tex/table_mh.tex').read())

for n in ['T1','T2','T3']:
    D=json.load(open(root/f'data/mh_{n}.json')); L0=D['lam_intact']; rec=[c for c in D['cases'] if c['lp']<=1]
    for k in ['none','self','2hop','central','2hop_brain']:
        o=[c[f'{k}_300'] for c in rec if not c[f'{k}_300']['collapse']]
        if o: print(n,k,'n',len(o),'lam',round(np.mean([x['lam'] for x in o])/L0,2),'lamLP',None if k=='none' else round(np.mean([x['lam_lp'] for x in o])/L0,2),'act',round(np.mean([x['act'] for x in o]),1),'failed',[len(x['failed']) for x in o])
