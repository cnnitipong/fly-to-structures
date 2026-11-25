"""Tables of the Supplementary material: OpenSees against the linear model case by case (S1), actuator layout (S2),
estimated forces in the heated zone (S3). Writes tex/supp_table_fe.tex, supp_table_layout.tex, supp_table_zone.tex."""
import json, numpy as np; from pathlib import Path
import fe_load
root=Path(__file__).resolve().parent.parent; TX=root/'tex'
def c(t): return 'col.' if t==20 else str(int(t))
# S1
FE=fe_load.load(); rows=[]
for n,D in FE.items():
    for ci in sorted({v['case'] for v in D.values()}):
        g={v['ctrl']:v for v in D.values() if v['case']==ci}; e0=next(iter(g.values()))['e0']
        cells=[]
        for k in ('none','self','2hop'):
            v=g.get(k); cells+= [c(v['t_lin']),c(v['t_fe']),('--' if v['nf_fe'] is None else str(v['nf_fe']))] if v else ['','','']
        rows.append(f"{n} & {ci+1} & {e0} & "+' & '.join(cells)+r' \\')
with open(TX/'supp_table_fe.tex','w') as f:
    f.write('\\begin{longtable}{lrr rrr rrr rrr}\n\\caption{Critical temperature (\\dC) of every fire case in the linear model (lin.) and in OpenSees (FE), and failed members besides the removed one at the OpenSees critical temperature (fail.); col.: collapse at the impact or in the first fire increment.}\\label{tab:s_fe}\\\\\n\\toprule\n')
    f.write(' & & & \\multicolumn{3}{c}{No control} & \\multicolumn{3}{c}{Self-only} & \\multicolumn{3}{c}{Two-hop}\\\\\n\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}\\cmidrule(lr){10-12}\nSystem & Case & Lost & lin. & FE & fail. & lin. & FE & fail. & lin. & FE & fail.\\\\\n\\midrule\\endfirsthead\n\\toprule System & Case & Lost & lin. & FE & fail. & lin. & FE & fail. & lin. & FE & fail.\\\\\\midrule\\endhead\n')
    f.write('\n'.join(rows)+'\n\\bottomrule\n\\end{longtable}\n')
# S2
out=[]
for n,full in (('T1',350),('T2',395)):
    d=json.load(open(root/f'data/mhpl_{n}.json')); p=json.load(open(root/f'data/mhp_{n}.json'))
    for fr in ('0.5','0.25'):
        m=d['meta'][fr]; r1={k:round(np.mean([x[0] for x in v])) for k,v in p[f'actfrac={fr}'].items()}
        def mm(t): return round(np.mean([x[0] for x in d[f'{fr}_{t}']]))
        for lay,lab in (('r1','random, seed 1'),('random2','random, seed 2'),('random3','random, seed 3'),('loadpath','around the 12 most loaded members'),('sens','largest influence')):
            a=(r1['self'],r1['2hop']) if lay=='r1' else (mm(lay+'_self'),mm(lay+'_2hop'))
            out.append(f"{n} & {m['n']} of {m['M']} & {lab} & {a[0]} & {a[1]}"+r' \\')
    out.append(r'\midrule')
with open(TX/'supp_table_layout.tex','w') as f:
    f.write('\\begin{table}[htbp]\\centering\\small\n\\caption{Mean critical temperature (\\dC) under the uniform fire with part of the members actuated, by layout. All members actuated: 264 and 350\\dC on T1, 223 and 395\\dC on T2 (self-only and two-hop).}\\label{tab:s_layout}\n\\begin{tabular}{lllrr}\\toprule\nSystem & Actuated & Layout & Self-only & Two-hop\\\\\\midrule\n')
    f.write('\n'.join(out[:-1])+'\n\\bottomrule\\end{tabular}\\end{table}\n')
# S3
V=[('none','no control'),('2hop','intact two-hop control'),('lock_blind','locked, forces unknown'),('lock_sense','locked, forces known'),('lock_sense_m85','known, zone target 0.85'),
   ('lock_sense_err10','10\\% error'),('lock_sense_err10_m85','10\\% error, zone target 0.85'),('lock_sense_err20','20\\% error'),('lock_sense_err20_m75','20\\% error, zone target 0.75')]
S=['T1','T2','T3','R1','F1']; D={n:json.load(open(root/f'data/mhd_{n}.json')) for n in S}; rows=[]
for k,lab in V:
    per=[np.mean([r[0] for r in D[n][k]]) for n in S]; allv=[r[0] for n in S for r in D[n][k]]
    rows.append(lab+' & '+' & '.join(str(round(x)) for x in per)+f' & {round(np.mean(allv))}'+r' \\')
with open(TX/'supp_table_zone.tex','w') as f:
    f.write('\\begin{table}[htbp]\\centering\\small\n\\caption{Mean critical temperature (\\dC) under the uniform fire when the devices of the heated zone fail and lock, two-hop control in the cool members. Error: a fixed relative error in the estimated force of each heated member, normally distributed with the given standard deviation.}\\label{tab:s_zone}\n\\begin{tabular}{lrrrrrr}\\toprule\nCase & T1 & T2 & T3 & R1 & F1 & all 39\\\\\\midrule\n')
    f.write('\n'.join(rows)+'\n\\bottomrule\\end{tabular}\\end{table}\n')
print('ok',len(rows),len(out))
