"""Devices in the fire zone: what the cool members can still do when the heated members lose their actuators.
Variants of two-hop control on the recoverable cases of each system (uniform fire, Section 4.6 setting):
  reset_blind  heated devices lost at fire start, actuators back to zero, no signal (the v11 case)
  lock_blind   heated actuators locked at their setting, no signal from the heated members
  lock_sense   heated actuators locked, their forces still known (thermocouples + model / equilibrium of cool neighbours)
  *_t200/_t300 the same, but the devices survive until the zone exceeds 200 or 300 C
  lock_sense_central  as lock_sense with every cool member listening to every member
  *_m85/_m75 a target utilisation of 0.85 or 0.75 for the heated members, whose forces are estimated
  lock_sense_err10/20 as lock_sense with a fixed error of 10 or 20 percent (one standard deviation) in each estimated zone force
Writes data/mhd_<name>.json; run: python src/mh_devloss.py T1"""
import sys,json,pathlib,numpy as np
here=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(here)); root=here.parent
import mh_compare as mc, mh_param as mp
from model import hop_mask
V={'none':dict(kind='none'),'2hop':dict(kind='grad'),
   'reset_blind':dict(kind='grad',zoneloss=True),
   'lock_blind':dict(kind='grad',zoneloss=True,lock=True),
   'lock_sense':dict(kind='grad',zoneloss=True,lock=True,zsense=True),
   'lock_blind_t200':dict(kind='grad',zoneloss=True,lock=True,tdev=200),
   'lock_sense_t200':dict(kind='grad',zoneloss=True,lock=True,zsense=True,tdev=200),
   'lock_blind_t300':dict(kind='grad',zoneloss=True,lock=True,tdev=300),
   'lock_sense_t300':dict(kind='grad',zoneloss=True,lock=True,zsense=True,tdev=300),
   'lock_sense_central':dict(kind='grad',zoneloss=True,lock=True,zsense=True,central=True),
   'lock_sense_err10':dict(kind='grad',zoneloss=True,lock=True,zsense=True,zerr=0.10),
   'lock_sense_err20':dict(kind='grad',zoneloss=True,lock=True,zsense=True,zerr=0.20),
   'lock_sense_err10_m85':dict(kind='grad',zoneloss=True,lock=True,zsense=True,zerr=0.10,ztarget=0.85),
   'lock_sense_err20_m75':dict(kind='grad',zoneloss=True,lock=True,zsense=True,zerr=0.20,ztarget=0.75),
   'lock_sense_m85':dict(kind='grad',zoneloss=True,lock=True,zsense=True,ztarget=0.85)}
if __name__=='__main__':
    name=sys.argv[1]
    if name in ('R1','F1'):
        import mh_cases; d=json.load(open(root/f'data/mhc_{name}.json')); T=mh_cases.STRUCT[name](); A=np.array(d['A']); FS=T.FS
        u0=np.abs(FS.solve(A/T.L,np.zeros(T.M))[1]).max(); cases=[c['removed'] for c in d['cases'] if 'tcr' in c]
    else: T,A,FS,u0,cases=mp.setup(name)
    NB2=hop_mask(T.NB,2); ALL=np.ones((T.M,T.M),bool); P=dict(mp.BASE)
    out_p=root/f'data/mhd_{name}.json'; out=json.load(open(out_p)) if out_p.exists() else {}
    out['cases']=[int(c) for c in cases]
    for key,cfg0 in V.items():
        if key in out: continue
        cfg=dict(cfg0); kind=cfg.pop('kind'); mask=ALL if cfg.pop('central',False) else NB2; res=[]
        for e0 in cases:
            zone=mp.zone_of(T,e0,P['radius'])
            t,nf,imp=mc.tcr3(T,FS,A,e0,zone,None,u0,kind,P,NB2=NB2,mask=mask,**cfg); res.append([t,nf,imp])
        out[key]=res; print(name,key,round(np.mean([r[0] for r in res])),[r[0] for r in res],flush=True)
        json.dump(out,open(out_p,'w'))
