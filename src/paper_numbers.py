"""Every number quoted in the text of the multi-hazard paper, recomputed from the data files."""
import json, numpy as np; from pathlib import Path
root=Path(__file__).resolve().parent.parent; D=lambda f: json.load(open(root/'data'/f))
R=lambda x: None if x!=x else int(round(x))
S=D('mh_summary.json'); POL=['none','self','1hop','2hop','central','2hop_brain']
print('== uniform fire, T1-T3')
for n in S:
    s=S[n]; print(n,'cases',s['ncases'],'rec',s['nrec'],'ideal',R(s['ideal_tcr_mean']),{k:R(s[k]['tcr_mean']) for k in POL})
    print('   impact all cases (failed, collapse%):',{k:(round(s['impact'][k]['failed'],1),R(100*s['impact'][k]['collapse'])) for k in POL})
    print('   survival 250..450:',{k:[R(s[k]['survival'][str(t)]*s['nrec']) for t in (200,250,300,350,400,450)] for k in POL})
MP={n:(lambda d: d.get('base',d.get('radius=1.5')))(D(f'mhp_{n}.json')) for n in ['T1','T2','T3']}
print('   tcr from mhp base (used in the text):',{n:{k:R(np.mean([x[0] for x in MP[n][k]])) for k in POL} for n in MP})
for n in ['T1','T2','T3']:
    d=D(f'mh_{n}.json'); rec=[c for c in d['cases'] if c['lp']<=1]; L0=d['lam_intact']
    tot=0; cool=0; peaks=[]
    for c in d['cases']:
        for k,v in c.items():
            if isinstance(v,dict) and 'collapse' in v:
                if v['collapse']:
                    tot+=1; st=[l['stage'] for l in v['log'] if l['collapse']]
                    cool+=(bool(st) and st[0]=='cooled')
    print(n,'collapses',tot,'in cooling',cool)
# no-control peak at fire onset (from bound file)
BD=D('mh_bound.json')
for n in BD: print(n,'no-control peak ratio at 300 C (mean):',round(np.mean([r['t']['nocontrol_300'] for r in BD[n]]),2))
print('ablation T2 (ideal peak at 600 C, mean):',S['T2'].get('ablation_t600'), 'ideal tcr strength-only/thermal-only:',S['T2'].get('ideal_tcr_strength'),S['T2'].get('ideal_tcr_thermal'))
print('== other structures')
for n in ['B1','R1','F1']:
    d=D(f'mhc_{n}.json'); cs=d['cases']; fc=[c for c in cs if 'tcr' in c]
    imp=lambda k: (np.mean([c['impact'][k]['failed'] for c in cs]),100*np.mean([c['impact'][k]['collapse'] for c in cs]))
    idl=[c['ideal_tcr'] for c in fc if c.get('ideal_tcr') is not None]
    print(n,'M',d['M'],'cases',len(cs),'fire',len(fc),'impact none',[round(x,1) for x in imp('none')],'self',R(imp('self')[1]),'1hop',R(imp('1hop')[1]),'2hop',R(imp('2hop')[1]),
          'tcr',{k:R(np.mean([c['tcr'][k][0] for c in fc])) for k in POL},'ideal',R(np.mean(idl)) if idl else None)
    print('   failed after (2hop) at tcr:',[c['tcr']['2hop'][1] for c in fc])
print('== parametric (T2 base and sweeps; T1 2hop)')
for n in ['T1','T2','T3']:
    d=D(f'mhp_{n}.json')
    for key in d:
        print(n,key,{k:R(np.mean([x[0] for x in d[key][k]])) for k in POL if k in d[key]})
print('== comparison'); X=D('mhx_summary.json')
for n in X: print(n,{k:(R(v[0]),None if v[1]!=v[1] else round(v[1],1),v[2],v[3]) for k,v in X[n].items() if v})
print('== time domain'); TS=D('mht_summary.json'); print(TS['names']);
for k,v in TS['mean'].items(): print(k,[None if x!=x else R(x) for x in v['res']],[None if x!=x else R(x) for x in v['free']])
for r in TS['paired']: print(r)
for n in ['T1','T2','T3','B1','R1','F1']:
    p=root/f'data/mht_{n}.json'
    if not p.exists(): continue
    M=json.load(open(p))
    for conf in ('prot_1.0','unprot_0.6'):
        if conf in M: print(n,conf,{k:R(np.mean([x[0] for x in v])) for k,v in M[conf].items()},{k:R(np.mean([x[2] for x in v])) for k,v in M[conf].items()})
    c=M['prot_0.6']; print(n,'failed at resistance',{k:round(np.mean([x[1] for x in v if x[1] is not None]),1) if any(x[1] is not None for x in v) else None for k,v in c.items()},'capped(240 survived)',{k:sum(x[3] is None for x in v) for k,v in c.items()})
print('== robustness')
for n in ['T1','T2','T3','B1','R1','F1']:
    p=root/f'data/mhr_{n}.json'
    if not p.exists(): continue
    M=json.load(open(p))
    for v,d in M.items(): print(n,v,{k:R(np.mean([x[0] for x in r])) for k,r in d.items()},{k:round(np.mean([x[1] for x in r if x[1] is not None]),1) if any(x[1] is not None for x in r) else None for k,r in d.items()})
print('== stats');
try:
    st=D('mh_stats.json')
    for k,v in st.items():
        for kk,s in v.items(): print(k,kk,s['n'],round(s['mean_diff'],1),[round(x,1) for x in s['ci']],f"{s['win']}/{s['tie']}/{s['loss']}",f"p={s['p']:.2g}")
except Exception as e: print('stats missing',e)
print('== FE')
try: print(json.dumps(D('fe_summary.json')))
except Exception as e: print('fe missing',e)
