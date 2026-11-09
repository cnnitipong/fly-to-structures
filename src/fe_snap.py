"""Deformed shapes from the OpenSees model for the figure: python3 fe_snap.py NAME CASE CTRL THMAX TAG -> data/fe_snap_TAG.json"""
import sys, json, numpy as np; from pathlib import Path
import fe_verify as F, mh_time as MT, mh_param as mp
root=Path(__file__).resolve().parent.parent
name,ci,k,th,tag=sys.argv[1],int(sys.argv[2]),sys.argv[3],float(sys.argv[4]),sys.argv[5]
T,A,FS,u0,cases=MT.setup_any(name); e0=cases[ci]; zone=mp.zone_of(T,e0,1.5); sn={}
o=F.run(name,T,A,e0,zone,F.pols(T)[k],th,snaps=sn)
json.dump(dict(name=name,case=ci,e0=int(e0),ctrl=k,thmax=th,out=o,zone=[int(z) for z in zone],el=T.el.tolist(),A=A.tolist(),snaps=sn),open(root/f'data/fe_snap_{tag}.json','w'))
print(tag,o,{t:(len(v['buckled']),len(v['removed'])) for t,v in sn.items()})
