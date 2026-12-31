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
# S4: truss with the topology and actuators of a published prototype
R=json.load(open(root/'data/mhc_P1.json'))['cases']; rows=[]
grp=[('chords, 12 cases',[r for r in R if r['removed']<=12]),('diagonals, 24 cases',[r for r in R if r['removed']>12]),('all 36',R)]
for act,lab in (('all','all 54'),('twelve','12 of 54')):
    for p,pl in (('none','no control'),('self','self-only'),('2hop','two-hop'),('central','centralised')):
        if p=='none' and act=='twelve': continue
        cells=[]
        for lr in ('1.0','0.6'):
            for _,g in grp: cells.append(str(round(np.mean([r[f'{p}_{act}_{lr}'][0] for r in g]))))
        rows.append(f"{'--' if p=='none' else lab} & {pl} & "+' & '.join(cells)+f" & {sum(r[f'{p}_{act}_1.0'][2] for r in R)} & {sum(r[f'{p}_{act}_0.6'][2] for r in R)}"+r' \\')
assert len(grp[0][1])==12 and len(grp[1][1])==24
with open(TX/'supp_table_proto.tex','w') as f:
    f.write('\\begin{table}[htbp]\\centering\\small\\setlength{\\tabcolsep}{4pt}\n\\caption{Truss P1, with the topology and actuator positions of the prototype of Reksowardojo et al.: mean critical temperature (\\dC) by lost member and load ratio, and number of the 36 cases that collapse at the impact.}\\label{tab:s_proto}\n\\begin{tabular}{llrrrrrrrr}\\toprule\n & & \\multicolumn{3}{c}{Load ratio 1.0} & \\multicolumn{3}{c}{Load ratio 0.6} & \\multicolumn{2}{c}{Collapse at impact}\\\\\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(l){9-10}\nActuated & Controller & chords & diagonals & all & chords & diagonals & all & 1.0 & 0.6\\\\\\midrule\n')
    f.write('\n'.join(rows)+'\n\\bottomrule\\end{tabular}\\end{table}\n')
# S5: wrong location of the damage
RT=lambda r: r.get('right_4') or r['right_1']                # equal wherever both were run
G={n:json.load(open(root/f'data/mhg_{n}.json')) for n in S}; H={n:json.load(open(root/f'data/mhs_{n}.json')) for n in S}
for n in S: assert [r['case'] for r in G[n]]==H[n]['cases']
V=[('LP, right member removed',lambda n:[RT(r)[0] for r in G[n]]),('LP, damage missed',lambda n:[r['missed_4'][0] for r in G[n]]),('LP, wrong member removed',lambda n:[r['wrong_4'][0] for r in G[n]]),
   ('Two-hop law, intact matrix',lambda n:[r[0] for r in H[n]['2hop_intact']]),('Centralised law, intact matrix',lambda n:[r[0] for r in H[n]['central_intact']]),('No control',lambda n:[r[0] for r in D[n]['none']])]
rows=[]; allv={}
for lab,g in V:
    v=[g(n) for n in S]; a=np.array(sum(v,[])); allv[lab]=a; rows.append(lab+' & '+' & '.join(str(round(np.mean(x))) for x in v)+f' & {round(a.mean())}'+r' \\')
with open(TX/'supp_table_diag.tex','w') as f:
    f.write('\\begin{table}[htbp]\\centering\\small\n\\caption{Mean critical temperature (\\dC) under the uniform fire when the online centralised LP has the right member removed from its model, no member removed, or the wrong one.}\\label{tab:s_diag}\n\\begin{tabular}{lrrrrrr}\\toprule\nController and its model & T1 & T2 & T3 & R1 & F1 & all 39\\\\\\midrule\n')
    f.write('\n'.join(rows)+'\n\\bottomrule\\end{tabular}\\end{table}\n')
b=allv['Two-hop law, intact matrix']; rng=np.random.default_rng(0)
for lab in list(allv)[:3]:
    d=b-allv[lab]; bs=np.mean(rng.choice(d,(10000,39)),1); print('two-hop minus',lab,round(d.mean(),1),np.round(np.percentile(bs,[2.5,97.5])),'higher/equal/lower',(d>0).sum(),(d==0).sum(),(d<0).sum())
print('\n'.join(rows)); print('LP impact collapses',{m:sum(((RT(r) if m=='right' else r[m+'_4'])[2] or [''])[0]=='impact' for n in S for r in G[n]) for m in ('right','missed','wrong')},'wrong member shares a joint',sum(r['shares_joint'] for n in S for r in G[n]),'one move per window',{m:[[r[m+'_1'][0] for r in G[n]]==[r[m+'_4'][0] for r in G[n]] for n in ('T1','T2','F1')] for m in ('right','missed','wrong')})
