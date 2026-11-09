"""Nonlinear verification of the sequential impact-fire-cooling analysis in OpenSees (OpenSeesPy 3.8).
Each member is a chain of corotational fibre beam-columns (dispBeamColumnThermal, Steel01Thermal with the EN 1993-1-2
reduction of strength and stiffness and the code thermal strain) with an in-plane bow of L/1000, pinned at the joints, plus a
short cold elastic actuator segment whose free elongation is imposed through an initial strain (InitStrainMaterial).
Buckling, yielding and post-buckling load shedding therefore come out of the analysis instead of the capacity check.
The controller is the same law as in the linear study: it reads the member forces from the FE model, predicts with the linear
sensitivity matrix S of the damaged, heated truss, and writes its actuator elongations back to the FE model."""
import sys, json, numpy as np; from pathlib import Path
import openseespy.opensees as ops
import multihazard as mh, mh_param as mp
from model import hop_mask
TRAMP=5.0
root=Path(__file__).resolve().parent.parent
E=210e9; FY=355e6; EPSY=FY/E; SL=3.0; AMAX=8e-3; D=0.226
LB0=0.5; CHI0=0.9529                     # FE resistance of the CHS member (lambda=0.5, bow L/1000) at 20 C: normalised capacity 1 <-> chi0*fy
NSEG=4; LACT=0.05; IMP=1/1000.; TRAMP=5.0; TREM=20.0; DT=0.01; ALPHAM=10.0; BETAK=1e-3; TWIN=0.4
def chi_a(lb):
    ph=0.5*(1+0.21*(lb-0.2)+lb**2); return 1/(ph+np.sqrt(ph**2-lb**2))
class FE:
    def __init__(s,T,A,e0,zone,seed=1):
        s.T=T; s.A=A; s.e0=e0; s.zone=set(zone.tolist()); s.sA=AMAX/A.max(); s.M=T.M
        rng=np.random.default_rng(seed); ops.wipe(); ops.logFile('/dev/null','-noEcho')
        ops.model('basic','-ndm',2,'-ndf',2)
        X=T.nodes*SL
        for n,(x,y) in enumerate(X): ops.node(n+1,float(x),float(y))
        fx={}
        for d in T.fixed: fx.setdefault(d//2,[0,0])[d%2]=1
        for n,f in fx.items(): ops.fix(int(n)+1,*f)
        P0=T.F*FY*CHI0*AMAX/A.max()
        for n in range(T.N):
            m=float(np.hypot(P0[2*n],P0[2*n+1])/9.81)+50.0; ops.mass(int(n)+1,m,m)
        ops.model('basic','-ndm',2,'-ndf',3)
        ops.uniaxialMaterial('Steel01Thermal',1,FY,E,0.01); ops.uniaxialMaterial('Steel01',2,FY,E,0.01)
        ops.uniaxialMaterial('Elastic',3,E); ops.uniaxialMaterial('InitStrainMaterial',4,3,0.0)
        ops.geomTransf('Corotational',1)
        s.mid={}; s.ends={}; s.ele={}; s.act={}; s.La={}; s.D={}; s.Aphys=np.zeros(T.M); nt=1000; et=1; st=1
        for e,(i,j) in enumerate(T.el):
            if e==e0: continue
            Lp=T.L[e]*SL; De=2*np.sqrt(2)*Lp/(LB0*93.9*np.sqrt(235/355)); s.D[e]=De   # CHS with the slenderness 0.5 of the linear model
            Aph=A[e]*s.sA; s.Aphys[e]=Aph; t=(De-np.sqrt(De**2-4*Aph/np.pi))/2; hot=e in s.zone   # exact annulus area
            ops.section('FiberThermal' if hot else 'Fiber',st); ops.patch('circ',1 if hot else 2,24,2,0.0,0.0,De/2-t,De/2,0.0,360.0)
            ops.section('Fiber',st+1); ops.patch('circ',4,24,2,0.0,0.0,De/2-t,De/2,0.0,360.0)
            ops.beamIntegration('Lobatto',st,st,3); ops.beamIntegration('Lobatto',st+1,st+1,3)
            p=X[i]; q=X[j]; L=np.linalg.norm(q-p); c=(q-p)/L; nrm=np.array([-c[1],c[0]]); sg=rng.choice([-1,1])
            xs=[0.0,LACT]+list(LACT+(1-LACT)*np.arange(1,NSEG+1)/NSEG); tags=[]
            for k,x in enumerate(xs):
                xb=(x-LACT)/(1-LACT) if x>LACT else 0.0
                pt=p+c*L*x+nrm*sg*IMP*L*np.sin(np.pi*xb); nt+=1; ops.node(nt,float(pt[0]),float(pt[1])); tags.append(nt)
            ops.equalDOF(int(i)+1,tags[0],1,2); ops.equalDOF(int(j)+1,tags[-1],1,2)
            ops.element('dispBeamColumn',et,tags[0],tags[1],1,st+1); s.act[e]=et; et+=1; el=[]
            for k in range(1,len(tags)-1):
                ops.element('dispBeamColumnThermal' if hot else 'dispBeamColumn',et,tags[k],tags[k+1],1,st); el.append(et); et+=1
            s.ele[e]=el; s.ends[e]=(tags[1],tags[-1]); s.mid[e]=tags[1+NSEG//2]; st+=2
            ops.parameter(int(e)+1); [ops.addToParameter(int(e)+1,'element',s.act[e],'section',str(q_),'epsInit') for q_ in (1,2,3)]
            s.La[e]=LACT*L
        s.Lph=T.L*SL
        ops.timeSeries('Path',1,'-time',0.0,TRAMP,1e9,'-values',0.0,1.0,1.0); ops.pattern('Plain',1,1)
        P=T.F*FY*CHI0*s.sA
        for n in range(T.N):
            if abs(P[2*n])+abs(P[2*n+1])>0:
                ops.load(int(n)+1,float(P[2*n]),float(P[2*n+1]))
        for e,(a,b) in s.ends.items():           # steel mass lumped at the member nodes
            m=float(7850*s.Aphys[e]*T.L[e]*SL/(NSEG+2))
            for nd in range(int(a)-1,int(b)+1): ops.mass(nd,m,m,0.0)
        if e0>=0:          # the removed member is replaced by its intact force, which is then ramped to zero (alternate-path removal)
            f0,_,_,_=mh.Fast(T).solve(A/T.L,np.zeros(T.M)); N0=f0[e0]*FY*CHI0*s.sA; i0,j0=T.el[e0]; c0=(X[j0]-X[i0])/np.linalg.norm(X[j0]-X[i0])
            ops.timeSeries('Path',3,'-time',0.0,TRAMP,TRAMP+TREM,1e9,'-values',0.0,1.0,0.0,0.0); ops.pattern('Plain',3,3)
            ops.load(int(i0)+1,float(N0*c0[0]),float(N0*c0[1])); ops.load(int(j0)+1,float(-N0*c0[0]),float(-N0*c0[1]))
        ops.timeSeries('Constant',2); s.tp=None; s.set_temp(20.0)
        ops.rayleigh(ALPHAM,0.0,0.0,BETAK); s.setup('Static')
        s.delta=np.zeros(T.M); s.temp=20.0; s.u0=None
    def set_temp(s,th):
        if s.tp is not None: ops.remove('loadPattern',s.tp)
        s.tp=(s.tp or 10)+1; ops.pattern('Plain',s.tp,2)
        for e in s.zone:
            if e in s.ele: ops.eleLoad('-ele',*s.ele[e],'-type','-beamThermal',float(th),-s.D[e]/2,float(th),s.D[e]/2)
        s.temp=th
    def setup(s,kind):
        ops.wipeAnalysis(); ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Transformation'); ops.test('NormUnbalance',20.0,40)
        ops.algorithm('Newton')
        if kind=='Static': ops.integrator('LoadControl',0.0); ops.analysis('Static')
        else: ops.integrator('Newmark',0.5,0.25); ops.analysis('Transient')
    def adv(s,dur):
        """advance the pseudo-time by dur: a static step (time = load factor of the Path series); if a member snaps
        through, a heavily damped implicit dynamic phase carries the structure to the next equilibrium"""
        ops.integrator('LoadControl',dur); ops.algorithm('Newton')
        if ops.analyze(1)==0: return True
        for alg,n in ((('KrylovNewton',),5),(('NewtonLineSearch',),20)):
            ops.algorithm(*alg); ops.integrator('LoadControl',dur/n); ok=ops.analyze(n)==0; ops.algorithm('Newton')
            if ok: return True
        s.setup('Transient'); nd=max(50,int(round(max(dur,1.0)/DT)))
        for _ in range(nd):
            if ops.analyze(1,DT)==0: continue
            ok=False
            for alg,sub in ((('KrylovNewton',),4),(('NewtonLineSearch',),10),(('ModifiedNewton','-initial'),20)):
                ops.algorithm(*alg); ok=ops.analyze(sub,DT/sub)==0; ops.algorithm('Newton')
                if ok: break
            if not ok: s.setup('Static'); return False
        s.setup('Static'); ops.integrator('LoadControl',0.0)
        return ops.analyze(1)==0
    def step(s,dl=0.0):
        return s.adv(TWIN/2)
    def set_delta(s,dn,n=1):
        """dn: actuator free elongations in yield elongations of a bay (normalised units); applied in n sub-steps"""
        d0=s.delta.copy()
        for k in range(1,n+1):
            d=d0+(dn-d0)*k/n
            for e in s.act: ops.updateParameter(int(e)+1,float(-d[e]*EPSY*SL/s.La[e]))
            if not s.step(0.0): return False
        s.delta=dn.copy(); return True
    def forces(s):
        """axial forces, normalised (positive tension)"""
        f=np.zeros(s.M)
        for e,el in s.ele.items(): f[e]=ops.eleResponse(el[NSEG//2],'section',2,'force')[0]/(FY*CHI0*s.sA)
        return f
    def state(s):
        """failed members: bow above L/50 (buckled) or tension above the rupture limit; maximum joint displacement"""
        buck=[]; rup=[]; f=s.forces()
        for e,(a,b) in s.ends.items():
            pa=np.array(ops.nodeCoord(a))+np.array(ops.nodeDisp(a)[:2]); pb=np.array(ops.nodeCoord(b))+np.array(ops.nodeDisp(b)[:2])
            pm=np.array(ops.nodeCoord(s.mid[e]))+np.array(ops.nodeDisp(s.mid[e])[:2]); c=(pb-pa)/np.linalg.norm(pb-pa)
            v=pm-pa; dev=abs(c[0]*v[1]-c[1]*v[0])
            if dev>s.Lph[e]/50: buck.append(e)
            th=s.temp if e in s.zone else 20.0
            if f[e]/s.A[e]>mh.ru(th)*mh.ky(th)/CHI0: rup.append(e)
        umax=max(np.abs(ops.nodeDisp(n+1)).max() for n in range(s.T.N))
        return sorted(set(buck)|set(rup)),umax,f
def controller(T,A,kind,steps,f,alive,temp_vec,dc,dm,target=0.95):
    """the law of Eq. (2) on the linear predictor, starting from the measured forces f"""
    if kind is None: return dc
    mask,p=kind; k=A*mh.kE(temp_vec)/T.L*np.where(alive,1,1e-3); FS=mh.Fast(T); _,_,S,_=FS.solve(k,np.zeros(T.M))
    fat=A*mh.ky(temp_vec); fac=A*mh.kc(temp_vec); Sm=S*mask; d0=dc.copy(); dc=dc.copy()
    for _ in range(steps):
        ff=f+S@(dc-d0); fa=np.where(ff>=0,fat,fac); rr=np.where(alive,np.abs(ff)/fa,0.); ov=np.where(alive,np.maximum(0,rr-target),0.)
        if p>2 and ov.max()>0: ov=ov*(ov/ov.max())**(p-2)
        den=((Sm/fa[:,None])**2).sum(0)+1e-12; g=((ov*np.sign(ff)/fa)[:,None]*Sm).sum(0); dc=np.clip(dc-0.2*g/den,-dm,dm)
    return dc
def run(name,T,A,e0,zone,pol,thmax,win=120,dTsub=5.0,nrem=40,seed=1,log=False):
    fe=FE(T,A,e0,zone,seed); M=T.M; alive=np.ones(M,bool); alive[e0]=False; dm=5.0*T.L*alive; dc=np.zeros(M)
    temp=np.full(M,20.0); out=dict(collapse=False,stage=None,failed=0,peak=0.0)
    def act(steps):
        nonlocal dc
        if pol is None: return True
        dc=controller(T,A,pol,steps,fe.forces(),alive,temp,dc,dm*alive); return fe.set_delta(dc)
    def check(stage):
        failed,umax,f=fe.state()
        for e in failed: alive[e]=False
        fa=np.where(f>=0,A*mh.ky(temp),A*mh.kc(temp)); r=np.where(alive,np.abs(f)/fa,0.)
        out['failed']=len(failed); out['peak']=max(out['peak'],float(r.max()))
        if umax>100*fe.u0 or len(failed)>0.15*M: out.update(collapse=True,stage=stage); return True
        return False
    def fail(stage): out.update(collapse=True,stage=stage); return out
    for k in range(10):
        if not fe.adv(TRAMP/10): return fail('load')                       # intact truss under its load
    fe.u0=max(np.abs(ops.nodeDisp(n+1)).max() for n in range(T.N))
    for k in range(nrem):                                           # member removal, the controller acting throughout
        if not fe.adv(TREM/nrem-TWIN/2) or not act(3*win//nrem): return fail('impact')
    if not fe.adv(1.0) or check('impact'): return fail('impact') if not out['collapse'] else out
    hist=list(np.linspace(20,thmax,9)[1:])+list(np.linspace(thmax,20,9)[1:]); th_old=20.0
    for inc,th in enumerate(hist):
        st='fire' if inc<8 else 'cooling'; ns=max(1,int(np.ceil(abs(th-th_old)/dTsub)))
        for k in range(1,ns+1):
            t_=th_old+(th-th_old)*k/ns; fe.set_temp(t_); temp[list(fe.zone)]=t_
            if not fe.adv(TWIN/2) or not act(max(1,win//ns)): return fail(st)
        th_old=th
        if check(st): return out
        if log: print(name,e0,thmax,inc,round(th),out,flush=True)
    return out
def pols(T): return {'none':None,'self':(hop_mask(T.NB,0),2),'2hop':(hop_mask(T.NB,2),2)}
if __name__=='__main__':
    name=sys.argv[1]; T,A,FS,u0,cases=mp.setup(name); P=pols(T)
    keys=sys.argv[2].split(',') if len(sys.argv)>2 else list(P)
    p=root/f'data/fe_{name}.json'; res=json.load(open(p)) if p.exists() else {}
    for k in keys:
        if k in res: continue
        rk=[]
        for e0 in cases:
            zone=mp.zone_of(T,e0,1.5); tcr=20; info=None
            for th in mp.GRID:
                o=run(name,T,A,e0,zone,P[k],th)
                if o['collapse']: info=o if info is None else info; break
                tcr=th; info=o
            rk.append(dict(e0=int(e0),tcr=tcr,failed=info['failed'] if info else None,stage=info.get('stage') if info else None))
            print(name,k,e0,tcr,info,flush=True)
        res[k]=rk; json.dump(res,open(p,'w'),indent=1)
