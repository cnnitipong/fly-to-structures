"""Summary of the device-loss study (mh_devloss.py): mean critical temperature per system and over all fire cases,
and paired comparisons. Writes data/mhd_summary.json."""
import json,pathlib,numpy as np
root=pathlib.Path(__file__).resolve().parent.parent; NAMES=['T1','T2','T3','R1','F1']
D={n:json.load(open(root/f'data/mhd_{n}.json')) for n in NAMES}
keys=[k for k in D['T1'] if k!='cases']; out={'per_system':{},'all':{},'paired':{}}
for k in keys:
    out['per_system'][k]={n:round(float(np.mean([r[0] for r in D[n][k]]))) for n in NAMES}
    allv=np.concatenate([[r[0] for r in D[n][k]] for n in NAMES]); out['all'][k]=dict(mean=round(float(allv.mean())),n=int(len(allv)))
def paired(a,b):
    x=np.concatenate([[r[0] for r in D[n][a]] for n in NAMES]); y=np.concatenate([[r[0] for r in D[n][b]] for n in NAMES]); d=x-y
    rng=np.random.default_rng(0); bs=[rng.choice(d,len(d)).mean() for _ in range(10000)]
    return dict(higher=int((d>0).sum()),same=int((d==0).sum()),lower=int((d<0).sum()),mean=round(float(d.mean())),ci=[round(float(np.percentile(bs,2.5))),round(float(np.percentile(bs,97.5)))])
for a,b in [('lock_blind','none'),('lock_sense','none'),('lock_sense','lock_blind'),('2hop','lock_sense'),('lock_blind_t200','none'),
            ('lock_sense_t200','none'),('lock_blind_t300','none'),('lock_sense_t300','none'),('lock_sense_central','lock_sense'),('lock_blind','reset_blind'),
            ('lock_sense_err10','none'),('lock_sense_err20','none'),('lock_sense_err10_m85','none'),('lock_sense_err20_m75','none'),('lock_sense_err10_m85','lock_blind')]:
    out['paired'][f'{a}-{b}']=paired(a,b)
json.dump(out,open(root/'data/mhd_summary.json','w'),indent=1)
print('system means'); [print(f'{k:20s}',out['per_system'][k],'all',out['all'][k]) for k in keys]
print('paired'); [print(f'{k:32s}',v) for k,v in out['paired'].items()]
