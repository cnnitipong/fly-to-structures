"""Linear truss (2D/3D) with member length actuators; neighbour-coupled local control after damage."""
import numpy as np
class Truss:
    def __init__(self,shape,load_nodes,fixed_x0=True):
        dim=len(shape); grids=np.meshgrid(*[np.arange(s) for s in shape],indexing='ij')
        self.nodes=np.stack([g.ravel() for g in grids],1).astype(float); self.N=len(self.nodes); self.dim=dim
        X=self.nodes; D=np.linalg.norm(X[:,None]-X[None],axis=2)
        self.el=np.array([(i,j) for i in range(self.N) for j in range(i+1,self.N) if 0<D[i,j]<1.5]); self.M=len(self.el)
        d=X[self.el[:,1]]-X[self.el[:,0]]; self.L=np.linalg.norm(d,axis=1); self.c=d/self.L[:,None]
        self.fixed=[dim*n+k for n in range(self.N) if X[n,0]==0 for k in range(dim)]
        self.free=np.setdiff1d(np.arange(dim*self.N),self.fixed)
        self.F=np.zeros(dim*self.N)
        for n in load_nodes: self.F[dim*n+(dim-1)]=-1.0/len(load_nodes)
        # neighbour graph: members sharing a node
        inc=np.zeros((self.M,self.N),bool); inc[np.arange(self.M),self.el[:,0]]=True; inc[np.arange(self.M),self.el[:,1]]=True
        self.NB=(inc@inc.T.astype(int))>0; np.fill_diagonal(self.NB,False)
    def dofs(self,e):
        i,j=self.el[e]; return [self.dim*i+k for k in range(self.dim)]+[self.dim*j+k for k in range(self.dim)]
    def forces(self,A,delta=None):
        dim=self.dim; K=np.zeros((dim*self.N,)*2); Fe=self.F.copy()
        for e in range(self.M):
            B=np.r_[-self.c[e],self.c[e]]; idx=self.dofs(e); K[np.ix_(idx,idx)]+=A[e]/self.L[e]*np.outer(B,B)
            if delta is not None: Fe[idx]+=A[e]/self.L[e]*delta[e]*B
        u=np.zeros(dim*self.N); u[self.free]=np.linalg.solve(K[np.ix_(self.free,self.free)],Fe[self.free])
        f=np.array([A[e]/self.L[e]*np.dot(np.r_[-self.c[e],self.c[e]],u[self.dofs(e)]) for e in range(self.M)])
        if delta is not None: f=f-A/self.L*delta
        return f
    def sens(self,A):
        f0=self.forces(A); S=np.zeros((self.M,self.M))
        for k in range(self.M):
            d=np.zeros(self.M); d[k]=1e-3; S[:,k]=(self.forces(A,d)-f0)/1e-3
        return S
def hop_mask(NB,h):
    M=len(NB); R=np.eye(M,dtype=bool)
    for _ in range(h): R=R|((R.astype(int)@NB.astype(int))>0)
    return R
def control(f_d,S,A,SA,mask,steps=600,dmax=1.0,noise=0.,dropout=0.,rng=None,tol=1.0,active=None,gain=0.2,target=0.95):
    """Scaled masked descent. f = f_d + S delta (linear). Agent k hears the overload signals e_j sgn(f_j)/f_a,j of the
    members j in its mask column, weights them by S_jk and normalises by the sum of squared sensitivities it hears
    (a Jacobi-type step), aiming at a utilisation 'target' below the limit. Removed members (active False) carry no stress."""
    M=len(f_d); fa=A*SA; delta=np.zeros(M); Sm=S*mask; hist=[]
    act=np.ones(M,bool) if active is None else active
    denom=((Sm/fa[:,None])**2).sum(0)+1e-12
    rng=rng or np.random.default_rng(0)
    for t in range(steps):
        f=f_d+S@delta; r=np.where(act,np.abs(f)/fa,0.); hist.append(r.max())
        fs=f*(1+noise*rng.standard_normal(M)) if noise else f
        ex=np.where(act,np.maximum(0,np.abs(fs)/fa-target)*np.sign(fs)/fa,0.)
        W=Sm if not dropout else Sm*np.where(rng.random((M,M))<dropout,0,1)*(~np.eye(M,dtype=bool))+Sm*np.eye(M,dtype=bool)
        g=(ex[:,None]*W).sum(0); delta=np.clip(delta-gain*g/denom,-dmax,dmax)
    hist=np.array(hist); conv=int(np.argmax(hist<=tol)) if (hist<=tol).any() else None
    r=np.where(act,np.abs(f_d+S@delta)/fa,0.)
    return dict(final=float(r.max()),conv=conv,act=float(np.abs(delta).sum()),hist=hist.tolist(),r=r.tolist(),delta=delta.tolist())
