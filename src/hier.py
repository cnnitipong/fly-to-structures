"""Hierarchical brain-VNC controller inspired by the whole-CNS connectome (brain + ventral nerve cord):
local 'VNC' circuits (1-hop members) propose directions; a few 'descending neurons' (one per region of the truss)
set the gain of their region from ascending force reports by a K-variable LP, the way descending neurons modulate
leg circuits rather than command joints."""
import json, numpy as np; from pathlib import Path; from scipy.optimize import linprog; from model import Truss, hop_mask, control
root=Path(__file__).resolve().parent.parent; R=json.load(open(root/'data/results.json'))
def regions(T,K):
    xm=(T.nodes[T.el[:,0],0]+T.nodes[T.el[:,1],0])/2; edges=np.linspace(xm.min()-1e-9,xm.max()+1e-9,K+1)
    return np.clip(np.searchsorted(edges,xm,side='right')-1,0,K-1)
def hier(fd,S,Ad,act,mask,reg,K,dm,cycles=80,target=0.95,amax=3.0):
    M=len(fd); fa=Ad; delta=np.zeros(M); Sm=S*mask; den=((Sm/fa[:,None])**2).sum(0)+1e-12; hist=[]
    for c in range(cycles):
        f=fd+S@delta; r=np.where(act,np.abs(f)/fa,0.); hist.append(r.max())
        e=np.where(act,np.maximum(0,r-target)*np.sign(f)/fa,0.)
        if not e.any(): break
        d=-(e[:,None]*Sm).sum(0)/den                      # VNC: local least-squares direction from 1-hop signals
        D=np.zeros((M,K))
        for k in range(K): D[reg==k,k]=d[reg==k]
        keep=np.where(np.abs(D).sum(0)>0)[0]; D=D[:,keep]; Kk=len(keep)
        if Kk==0: break
        Y=S@D; idx=np.where(act)[0]                         # brain: ascending forces + response of each region's proposal
        A_ub=[];b_ub=[]
        for j in idx:
            A_ub.append(np.r_[Y[j],-fa[j]]); b_ub.append(-f[j]); A_ub.append(np.r_[-Y[j],-fa[j]]); b_ub.append(f[j])
        for m in np.where(np.abs(D).sum(1)>0)[0]:          # stroke limits
            A_ub.append(np.r_[D[m],0]); b_ub.append(dm[m]-delta[m]); A_ub.append(np.r_[-D[m],0]); b_ub.append(dm[m]+delta[m])
        cobj=np.r_[np.zeros(Kk),1.0]
        res=linprog(cobj,A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=[(-1,amax)]*Kk+[(0,None)],method='highs')
        if not res.success: break
        delta=np.clip(delta+D@res.x[:Kk],-dm,dm)               # descending gains broadcast to the regions
    r=np.where(act,np.abs(fd+S@delta)/fa,0.)
    return dict(final=float(r.max()),act=float(np.abs(delta).sum()),hist=hist)
if __name__=='__main__':
    out={}
    for n in ['T1','T2']:
        r=R[n]; T=Truss(tuple(r['shape']),r['load_nodes']); A=np.array(r['A']); dm=5.0*T.L; m1=hop_mask(T.NB,1); m2=hop_mask(T.NB,2)
        out[n]=[]
        for c in r['cases']:
            e=c['removed']; Ad=A.copy(); Ad[e]*=1e-3; act=Ad>1e-2*A; fd=T.forces(Ad); S=T.sens(Ad)
            row={'removed':e,'lp':c['lp'],'r0':c['r0'],'self':c['self']['final'],'1hop':c['1hop']['final'],'2hop':c['2hop']['final'],'central':c['central']['final'],
                 'act_central':c['central']['act'],'act_2hop':c['2hop']['act']}
            for K in (1,2,4,8):
                h=hier(fd,S,Ad,act,m1,regions(T,K),K,dm); row[f'H1_K{K}']=h['final']; row[f'H1_K{K}_act']=h['act']
            h=hier(fd,S,Ad,act,m2,regions(T,4),4,dm); row['H2_K4']=h['final']; row['H2_K4_act']=h['act']
            out[n].append(row)
            print(n,e,'lp %.3f | self %.3f 1h %.3f 2h %.3f C %.3f | H1 K1 %.3f K2 %.3f K4 %.3f K8 %.3f | H2K4 %.3f | act C %.1f H1K4 %.1f'%(
                c['lp'],row['self'],row['1hop'],row['2hop'],row['central'],row['H1_K1'],row['H1_K2'],row['H1_K4'],row['H1_K8'],row['H2_K4'],row['act_central'],row['H1_K4_act']))
    json.dump(out,open(root/'data/hier.json','w'),indent=1)
