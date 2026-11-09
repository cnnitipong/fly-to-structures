"""Single restrained member in the OpenSees model: axial force under heating with the actuator locked and with the
actuator retracting by the free thermal elongation at every temperature step (data/fe_member.json)."""
import json, numpy as np; from pathlib import Path
import openseespy.opensees as ops, fe_verify as F, multihazard as mh
root=Path(__file__).resolve().parent.parent
E,FY=F.E,F.FY; L=3.0; A=4e-3
def run(active):
    De=2*np.sqrt(2)*L/(F.LB0*93.9*np.sqrt(235/355)); t=(De-np.sqrt(De**2-4*A/np.pi))/2
    ops.wipe(); ops.logFile('/dev/null','-noEcho'); ops.model('basic','-ndm',2,'-ndf',3)
    xs=[0.0,F.LACT]+list(F.LACT+(1-F.LACT)*np.arange(1,F.NSEG+1)/F.NSEG); n=len(xs)
    for k,x in enumerate(xs):
        xb=(x-F.LACT)/(1-F.LACT) if x>F.LACT else 0.0; ops.node(k+1,x*L,F.IMP*L*np.sin(np.pi*xb))
    ops.fix(1,1,1,0); ops.fix(n,1,1,0)
    ops.uniaxialMaterial('Steel01Thermal',1,FY,E,0.01); ops.uniaxialMaterial('Elastic',3,E); ops.uniaxialMaterial('InitStrainMaterial',4,3,0.0)
    ops.section('FiberThermal',1); ops.patch('circ',1,24,2,0.0,0.0,De/2-t,De/2,0.0,360.0)
    ops.section('Fiber',2); ops.patch('circ',4,24,2,0.0,0.0,De/2-t,De/2,0.0,360.0)
    ops.geomTransf('Corotational',1); ops.beamIntegration('Lobatto',1,1,3); ops.beamIntegration('Lobatto',2,2,3)
    ops.element('dispBeamColumn',1,1,2,1,2)
    for k in range(2,n): ops.element('dispBeamColumnThermal',k,k,k+1,1,1)
    ops.parameter(1); [ops.addToParameter(1,'element',1,'section',str(q),'epsInit') for q in (1,2,3)]
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain'); ops.test('NormUnbalance',1.0,60); ops.algorithm('Newton')
    ops.integrator('LoadControl',0.0); ops.analysis('Static'); out=[]; tp=None
    for th in np.arange(20,605,5.0):
        if tp: ops.remove('loadPattern',tp)
        tp=int(th); ops.timeSeries('Constant',tp); ops.pattern('Plain',tp,tp)
        for k in range(2,n): ops.eleLoad('-ele',k,'-type','-beamThermal',float(th),-De/2,float(th),De/2)
        if active: ops.updateParameter(1,float(mh.eth(np.array([th]))[0]*mh.EPSY*L*(1-F.LACT)/(F.LACT*L)))
        ok=ops.analyze(1)
        if ok!=0:
            ops.algorithm('KrylovNewton'); ok=ops.analyze(1); ops.algorithm('Newton')
        N=ops.eleResponse(3,'section',2,'force')[0] if ok==0 else np.nan
        out.append((float(th),float(N/(FY*A))))
    return out
if __name__=='__main__':
    res={'locked':run(False),'active':run(True)}
    th=np.arange(20,605,5.0); res['linear_restrained']=[(float(t),float(-mh.kE(t)*mh.eth(np.array([t]))[0]*mh.EPSY*E/FY)) for t in th]
    res['capacity_fe']=[(float(t),float(-mh.kc(t)*0.9529)) for t in th]
    json.dump(res,open(root/'data/fe_member.json','w'))
    for k in ('locked','active'): print(k,[ (t,round(n,3)) for t,n in res[k][::12]])
