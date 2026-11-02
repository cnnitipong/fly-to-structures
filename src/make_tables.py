"""LaTeX table bodies generated from data/numbers.json so that manuscript numbers cannot drift from the data."""
import json; from pathlib import Path
root=Path(__file__).resolve().parent.parent; N=json.load(open(root/'data/numbers.json')); R=json.load(open(root/'data/results.json'))
L=['self','1hop','2hop','central']; lab={'self':'self-only','1hop':'1-hop','2hop':'2-hop','central':'centralised'}
def fmt(x,f): return '--' if x is None else f.format(x)
# structures
rows=[]
for n,name in [('T1','T1 planar 7$\\times$4'),('T2','T2 planar 13$\\times$5'),('T3','T3 spatial 7$\\times$3$\\times$3')]:
    d=N[n]; rows.append(f"{name} & {d['N']} & {d['M']} & {d['cases']} & {d['r0_range'][0]:.2f}--{d['r0_range'][1]:.2f} & {d['feasible']['n']} & {d['marginal']['n']} & {d['infeasible']['n']} & {d['links']['1hop']} & {d['links']['2hop']} & {d['links']['central']} \\\\")
open(root/'tex/table_structures.tex','w').write('\n'.join(rows)+'\n\\bottomrule\n')
# results by category
rows=[]
for n in ['T1','T2','T3']:
    for g,gl in [('feasible','feasible'),('marginal','marginal'),('infeasible','infeasible')]:
        d=N[n][g]
        if d['n']==0: continue
        for k in L:
            e=d[k]; rows.append(f"{n} & {gl} ({d['n']}, LP {d['lp']:.2f}) & {lab[k]} & {e['final']:.3f} & {e['worst']:.3f} & {e['solved']}/{d['n']} & {fmt(e['steps'],'{:.0f}')} & {e['act']:.1f} \\\\")
        rows.append('\\midrule')
open(root/'tex/table_results.tex','w').write('\n'.join(rows[:-1])+'\n\\bottomrule\n')
# severity
rows=[]
for n in ['T2','T3']:
    d=N[n]['sev']
    for k in L: e=d[k]; rows.append(f"{n} & {d['n']} & {d['lp']:.2f} & {lab[k]} & {e['final']:.3f} & {e['worst']:.3f} & {e['solved']}/{d['n']} & {e['act']:.1f} \\\\")
    rows.append('\\midrule')
open(root/'tex/table_severity.tex','w').write('\n'.join(rows[:-1])+'\n\\bottomrule\n')
# prose numbers
h=json.load(open(root/'data/sensitivity_vs_hop.json'))
print('hop medians',[round(x,3) for x in h['median']])
for n in ['T1','T2','T3']:
    d=N[n]; print(n,'mass',round(d['mass'],1),'cases',d['cases'],'r0 range',[round(x,2) for x in d['r0_range']],'mean r0',round(d['r0'],2),{g:(d[g]['n'],round(d[g].get('lp',0),2)) for g in ['feasible','marginal','infeasible']})
    for g in ['feasible','marginal','infeasible']:
        if d[g]['n']: print('  ',g,{k:(round(d[g][k]['final'],3),round(d[g][k]['worst'],3),d[g][k]['solved'],d[g][k]['steps'],round(d[g][k]['act'],1)) for k in L})
    if 'sev' in d: print('  sev',d['sev']['n'],'r0',round(d['sev']['r0'],2),'lp',round(d['sev']['lp'],2),'feasible',d['sev']['n_feasible'],{k:(round(d['sev'][k]['final'],3),d['sev'][k]['solved'],round(d['sev'][k]['act'],1)) for k in L})
d=N['T2']
for g in ['feasible','marginal']: print('T2 noise/drop',g,{k:(round(d[g][k]['final'],3),round(d[g][k]['worst'],3),d[g][k]['solved']) for k in ['1hop','1hop_noise0.05','1hop_noise0.1','1hop_drop0.2','1hop_drop0.5']})
c=R['T2']['cases'][1]; print('T2 case1 r0',round(c['r0'],2),'lp',round(c['lp'],2),{k:(round(c[k]['final'],3),c[k]['conv'],round(c[k]['act'],1)) for k in L},'self plateau',round(max(c['self']['hist'][100:]),3))
import numpy as np; print('case1 max |delta| 1hop',round(max(abs(np.array(c['1hop']['delta']))),2),'central',round(max(abs(np.array(c['central']['delta']))),2))
c0=R['T2']['cases'][0]; print('T2 case0 r0',round(c0['r0'],2),'lp',round(c0['lp'],2),{k:round(c0[k]['final'],3) for k in L})
for n in ['T1','T2']:
    cs=[cc for cc in R[n]['cases'] if cc['lp']>0.9]; print(n,'hard',len(cs),{k:round(np.mean([cc[k]['final'] for cc in cs]),3) for k in L},'lp',round(np.mean([cc['lp'] for cc in cs]),3))
c3=R['T3']['cases'][0]; print('T3 case0 r0',round(c3['r0'],2),'max delta 1hop',round(max(abs(np.array(c3['1hop']['delta']))),2),{k:c3[k]['conv'] for k in L})
