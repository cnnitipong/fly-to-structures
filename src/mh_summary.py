"""Summaries of the multi-hazard study -> data/mh_summary.json"""
import json, numpy as np; from pathlib import Path
root=Path(__file__).resolve().parent.parent
POL=['none','self','1hop','2hop','central','1hop_brain','2hop_brain']; TH=[150,200,250,300,350,400,450,500,550,600,650,700]
out={}
for n in ['T1','T2','T3']:
    p=root/f'data/mh_{n}.json'
    if not p.exists(): continue
    D=json.load(open(p)); Call=D['cases']; L0=D['lam_intact']; C=[c for c in Call if c['lp']<=1.0]
    s={'lam_intact':L0,'ncases':len(Call),'nrec':len(C)}
    for k in POL:   # impact stage, all cases (independent of fire: take the 400 C run, impact log entry)
        imp=[[l for l in c[f'{k}_150']['log'] if l['stage']=='impact+control'][0] for c in Call]
        s.setdefault('impact',{})[k]=dict(collapse=float(np.mean([l['collapse'] for l in imp])),failed=float(np.mean([l['failed'] for l in imp])),
            survive_rec=float(np.mean([not l['collapse'] for l,c in zip(imp,Call) if c['lp']<=1.0])),failed_rec=float(np.mean([l['failed'] for l,c in zip(imp,Call) if c['lp']<=1.0])))
    for k in POL:
        surv={th:float(np.mean([not c[f'{k}_{th}']['collapse'] for c in C])) for th in TH}
        tcr=[]
        for c in C:
            t=20
            for th in TH:
                if c[f'{k}_{th}']['collapse']: break
                t=th
            tcr.append(t)
        nf={th:float(np.mean([len(c[f'{k}_{th}']['failed']) for c in C if not c[f'{k}_{th}']['collapse']] or [np.nan])) for th in TH}
        zero={th:float(np.mean([(not c[f'{k}_{th}']['collapse']) and len(c[f'{k}_{th}']['failed'])==0 for c in C])) for th in TH}
        lam={th:float(np.mean([c[f'{k}_{th}']['lam']/L0 for c in C if not c[f'{k}_{th}']['collapse']] or [np.nan])) for th in TH}
        s[k]=dict(survival=surv,no_cascade=zero,tcr_mean=float(np.mean(tcr)),tcr=tcr,failed=nf,lam_rel=lam)
    out[n]=s
json.dump(out,open(root/'data/mh_summary.json','w'),indent=1)
for n,s in out.items():
    print(n,'cases',s['ncases'],'recoverable',s['nrec'],'lam_intact',round(s['lam_intact'],3)); print('  impact',{k:(round(v['collapse'],2),round(v['failed'],1),round(v['survive_rec'],2),round(v['failed_rec'],1)) for k,v in s['impact'].items()})
    for k in POL: print(f"  {k:11s} Tcr {s[k]['tcr_mean']:.0f}  survive",[round(s[k]['survival'][t],2) for t in TH],' no-cascade',[round(s[k]['no_cascade'][t],2) for t in TH],' lam@500',round(s[k]['lam_rel'][500],2))
# ideal bound and ablation
B=json.load(open(root/'data/mh_bound.json'))
def tcr_of(ts):
    t=20
    for th in TH:
        if ts[th] is None or ts[th]>1.0: break
        t=th
    return t
for n in out:
    rows=B[n]; out[n]['ideal_tcr']=[tcr_of({th:r['t'][f'full_{th}'] for th in TH}) for r in rows]; out[n]['ideal_tcr_mean']=float(np.mean(out[n]['ideal_tcr']))
    D=json.load(open(root/f'data/mh_{n}.json')); rec=[c for c in D['cases'] if c['lp']<=1.0]
    for k in POL: out[n][k]['tcr_rec']=[ (lambda c: (lambda t: t)(next((TH[i-1] if i>0 else 20) for i,th in enumerate(TH+[999]) if th==999 or c[f'{k}_{th}']['collapse'])))(c) for c in rec]; out[n][k]['tcr_rec_mean']=float(np.mean(out[n][k]['tcr_rec']))
    if n=='T2':
        out[n]['ablation']={m:float(np.mean([tcr_of({th:r['t'][f'{m}_{th}'] for th in TH}) for r in rows])) for m in ['full','strength','thermal']}
        out[n]['ablation_t600']={m:float(np.mean([r['t'][f'{m}_600'] for r in rows])) for m in ['full','strength','thermal']}
    print(n,'ideal Tcr',out[n]['ideal_tcr'],'mean',out[n]['ideal_tcr_mean'],{k:round(out[n][k]['tcr_rec_mean']) for k in POL}, out[n].get('ablation'),out[n].get('ablation_t600'))
json.dump(out,open(root/'data/mh_summary.json','w'),indent=1)
