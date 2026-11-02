import numpy as np; from scipy.optimize import linprog
def lp_opt(fd,S,Ad,act,dm):
    """true centralised optimum: min peak ratio t subject to |f_d+S delta| <= t A sigma_a and |delta| <= stroke (linear programme)."""
    M=len(fd); idx=np.where(act)[0]; c=np.zeros(M+1); c[-1]=1; Aub=[]; bub=[]
    for j in idx:
        row=np.zeros(M+1); row[:M]=S[j]; row[-1]=-Ad[j]; Aub.append(row); bub.append(-fd[j])
        row=np.zeros(M+1); row[:M]=-S[j]; row[-1]=-Ad[j]; Aub.append(row); bub.append(fd[j])
    res=linprog(c,A_ub=np.array(Aub),b_ub=np.array(bub),bounds=[(-d,d) for d in dm]+[(0,None)],method='highs')
    return float(res.x[-1]) if res.success else None
def size(T,util=0.8,amin=0.25,it=8):
    """fully stressed sizing: every member at util of the allowable stress (=1), minimum area amin x largest."""
    A=np.ones(T.M)
    for _ in range(it):
        f=T.forces(A); A=np.maximum(np.abs(f)/util,amin*np.abs(f).max()/util)
    return A
