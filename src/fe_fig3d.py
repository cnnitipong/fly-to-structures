"""3D rendering of the deformed OpenSees model (figFE2), in the style of an FE post-processor: members as tubes with their
real diameters, coloured by utilisation |N|/N_Rd, undeformed shape as a ghost, heated zone as a translucent fire volume.
usage: python3 fe_fig3d.py TAG:snapkey:title ...   (python3 fe_fig3d.py with no argument uses the paper panels)"""
import sys, json, numpy as np; from pathlib import Path
import pyvista as pv
import multihazard as mh
import matplotlib as mpl; from matplotlib.colors import ListedColormap
pv.OFF_SCREEN=True
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
SPECS=[a.split(':',3) for a in sys.argv[1:]] or [
    ['T2c5_none_400','final','(a) No control','Fire to 400 °C: last converged increment at 68 °C, collapse in the next increment'],
    ['T2c5_self_500','final','(b) Self-only control','Fire to 500 °C: last converged increment at 440 °C (1 member buckled), collapse in the next'],
    ['T2c5_2hop_500','final','(c) Two-hop control','Fire 500 °C and cooling to 20 °C: converged, 3 members buckled']]
BOW=2.5; CHI0=0.9529; SL=3.0
CMAP=ListedColormap(mpl.colormaps['jet'](np.linspace(0.0,1.0,12)))      # banded rainbow contour, as in Abaqus/ANSYS
def dia(L): return 2*np.sqrt(2)*L/(0.5*93.9*np.sqrt(235/355))    # CHS of the OpenSees model, slenderness 0.5
def to3(p): p=np.asarray(p,float); return np.c_[p[:,0],np.zeros(len(p)),p[:,1]]   # planar truss in the x-z plane
pl=pv.Plotter(shape=(len(SPECS),1),off_screen=True,window_size=(2400,950*len(SPECS)),border=True,border_color='#6b6b6b',border_width=2)
for r,(tag,key,title,stage) in enumerate(SPECS):
    D=json.load(open(root/f'data/fe_snap_{tag}.json')); S=D['snaps'][key]; X=np.array(S['X']); el=np.array(D['el']); A=np.array(D['A'])
    zone=set(D['zone']); th=S['temp']; f=np.array(S['f']); buck=set(S['buckled']); rem=set(S['removed']); e0=D['e0']
    temp=np.array([th if e in zone else 20. for e in range(len(el))])
    util=np.where(f>=0,np.abs(f)/(A*mh.ky(temp)/CHI0),np.abs(f)/(A*mh.kc(temp)))
    pl.subplot(r,0); pl.set_background('white',top='#aebfd8')
    tubes=[]; ghosts=[]; jpos={}; jrad={}
    Amax=A.max()
    for e,(i,j) in enumerate(el):
        rad=0.05+0.09*np.sqrt(A[e]/Amax)                           # CHS drawn with a radius growing with its area
        ghosts.append(pv.Line(to3([X[i]])[0],to3([X[j]])[0]))
        if e==e0 or e in rem: continue                              # deleted elements are not drawn, as in an FE post-processor
        g=np.array(S['geo'][str(e)]); c_=(g[-1]-g[0])/np.linalg.norm(g[-1]-g[0]); chord=g[0]+np.outer((g-g[0])@c_,c_)   # projection on the chord: only the transverse bow is magnified
        pts=to3(chord+BOW*(g-chord))
        for n_,p_ in ((i,pts[0]),(j,pts[-1])): jpos.setdefault(n_,[]).append(p_); jrad[n_]=max(jrad.get(n_,0),rad)
        sp=pv.lines_from_points(pts)
        t=sp.tube(radius=rad,n_sides=24,capping=False); t['UTIL']=np.full(t.n_points,min(util[e],1.0)); tubes.append(t)
        if e in buck:
            pl.add_mesh(sp.tube(radius=rad*2.2,n_sides=24),color='#ff2fa0',opacity=0.30)
    joints=[pv.Sphere(radius=1.35*jrad[n_],center=np.mean(v,axis=0),theta_resolution=24,phi_resolution=24) for n_,v in jpos.items()]
    pl.add_mesh(pv.merge(joints),color='#d9d9d9',smooth_shading=True,specular=0.4,ambient=0.3)
    pl.add_mesh(pv.merge(ghosts),color='#ffffff',line_width=1.5,opacity=0.9)
    pl.add_mesh(pv.merge(tubes),scalars='UTIL',cmap=CMAP,clim=[0,1.0],n_colors=12,smooth_shading=True,ambient=0.25,diffuse=0.75,specular=0.25,
                show_edges=False,scalar_bar_args=dict(title='UTIL'+' '*r+'\nN/N_Rd\n',vertical=True,position_x=0.015,position_y=0.36,width=0.035,height=0.56,
                n_labels=13,fmt='%+.3e',title_font_size=20,label_font_size=17,color='black',font_family='arial',bold=False))
    i0,j0=el[e0]; pl.add_mesh(pv.Line(to3([X[i0]])[0],to3([X[j0]])[0]),color='black',line_width=4,style='wireframe')
    pl.add_point_labels([to3([(X[i0]+X[j0])/2])[0]+np.array([0,-0.5,0.7])],['removed element (impact)'],font_size=17,text_color='black',shape='rect',shape_color='white',shape_opacity=0.8,show_points=False,always_visible=True)
    zp=np.array([X[k] for e in zone for k in el[e]]); lo=zp.min(0)-0.6; hi=zp.max(0)+0.6
    pl.add_mesh(pv.Box(bounds=(lo[0],hi[0],-1.2,1.2,lo[1],hi[1])),color='#ff7a1a',opacity=0.10)
    pl.add_mesh(pv.Box(bounds=(lo[0],hi[0],-1.2,1.2,lo[1],hi[1])),color='#ff7a1a',style='wireframe',line_width=1.5,opacity=0.8)
    for n in range(len(X)):
        if X[n][0]==X[:,0].min():
            c=to3([X[n]])[0]; pl.add_mesh(pv.Cone(center=c+np.array([-0.45,0,0]),direction=(1,0,0),height=0.7,radius=0.35,resolution=20),color='#1f9e3a')
    pl.add_text(title,position='upper_right',font_size=17,color='black',font='arial')
    pl.add_text(f'Model: T2 cantilever truss, 208 beam-column members x 5 elements    Solver: OpenSees 3.8 (corotational fibre, Steel01Thermal)\n'
                f'Step: {stage}\nPrimary var: UTIL = abs(N)/N_Rd, N_Rd = buckling or rupture resistance at temperature\n'
                f'Deformed var: U    Deformation scale factor: +1.000e+00 (member bow x{BOW:g})    Orange box: heated zone    Pink: buckled    Grey spheres: joints',
                position='lower_left',font_size=12,color='black',font='courier')
    pl.add_axes(line_width=4,viewport=(0.9,0.0,1.0,0.22),xlabel='X',ylabel='Y',zlabel='Z',labels_off=False)
    pl.camera_position=[(18-24,-44,6+15),(18.5,0,5),(0,0,1)]; pl.camera.zoom(1.25)
pl.screenshot(str(P/'figFE2.png'),scale=1)
from PIL import Image
im=Image.open(P/'figFE2.png').convert('RGB'); im.save(P/'figFE2.pdf',resolution=300); print('saved',im.size)
