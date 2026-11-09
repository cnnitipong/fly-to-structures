"""Paired statistics of two-hop control against each alternative, over all cases of the six structures:
mean difference with a 95 percent bootstrap interval, wins/ties/losses and the exact two-sided Wilcoxon signed-rank test
(zero differences dropped). Uniform fire: critical temperature; standard fire: fire resistance and damage-free resistance."""
import json, numpy as np; from pathlib import Path; from scipy.stats import wilcoxon
root=Path(__file__).resolve().parent.parent; rng=np.random.default_rng(0)
def paired(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float); d=a-b; n=len(d)
    bs=[rng.choice(d,n).mean() for _ in range(5000)]; lo,hi=np.percentile(bs,[2.5,97.5])
    nz=d[d!=0]; p=float(wilcoxon(nz).pvalue) if len(nz)>0 else 1.0
    return dict(n=n,mean_diff=float(d.mean()),ci=[float(lo),float(hi)],win=int((d>0).sum()),tie=int((d==0).sum()),loss=int((d<0).sum()),p=p)
def uniform():
    T={}
    for n in ['T1','T2','T3']:
        d=json.load(open(root/f'data/mhp_{n}.json')); d=d.get('base',d.get('radius=1.5')); T[n]={k:[x[0] for x in v] for k,v in d.items()}
    for n in ['B1','R1','F1']:
        cs=[c for c in json.load(open(root/f'data/mhc_{n}.json'))['cases'] if 'tcr' in c]
        if cs: T[n]={k:[c['tcr'][k][0] for c in cs] for k in cs[0]['tcr']}
    out={}
    for alt in ['none','self','1hop','central','2hop_brain']:
        a=[];b=[]
        for n in T:
            if alt in T[n]: a+=T[n]['2hop']; b+=T[n][alt]
        out[alt]=paired(a,b)
    return out
def standard(conf='prot_0.6'):
    out={}
    for idx,lab in ((0,'resistance'),(2,'damage_free')):
        for alt in ['none','self','central','2hop_brain','lp']:
            a=[];b=[]
            for n in ['T1','T2','T3','B1','R1','F1']:
                p=root/f'data/mht_{n}.json'
                if not p.exists(): continue
                D=json.load(open(p)).get(conf,{})
                if '2hop' in D and alt in D: a+=[x[idx] for x in D['2hop']]; b+=[x[idx] for x in D[alt]]
            if a: out[f'{lab}_{alt}']=paired(a,b)
    return out
if __name__=='__main__':
    res=dict(uniform=uniform(),**{c:standard(c) for c in ('prot_0.6','prot_1.0','unprot_0.6')})
    json.dump(res,open(root/'data/mh_stats.json','w'),indent=1)
    for k,v in res.items():
        for kk,s in v.items(): print(k,kk,s['n'],round(s['mean_diff'],1),[round(x,1) for x in s['ci']],f"{s['win']}/{s['tie']}/{s['loss']}",f"p={s['p']:.2g}")
