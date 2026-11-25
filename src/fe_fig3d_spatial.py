"""Deformed OpenSees models of the spatial systems (T3, R1) for the Supplementary material (figFE3), in the style of
fe_fig3d.py: members as tubes coloured by utilisation |N|/N_Rd, undeformed shape as a ghost, heated zone as a box,
buckled members haloed, removed member black.
usage: OUT=name python3 fe_fig3d_spatial.py TAG:snapkey:title ...  -> figures/panels/<OUT>.pdf (default figFE3)"""
import sys, os, json, numpy as np; from pathlib import Path
import pyvista as pv
import multihazard as mh
import matplotlib as mpl; from matplotlib.colors import ListedColormap, BoundaryNorm; from matplotlib.cm import ScalarMappable
import matplotlib.pyplot as plt; from PIL import Image
from webstyle import INK, MUTED
pv.OFF_SCREEN=True
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
OUT=os.environ.get('OUT','figFE3'); SPECS=[a.split(':',2) for a in sys.argv[1:]]
BOW=2.5; CHI0=0.9529
CMAP=ListedColormap(mpl.colormaps['jet'](np.linspace(0.0,1.0,12)))
crops=[]
for tag,key,title in SPECS:
    D=json.load(open(root/f'data/fe_snap_{tag}.json')); S=D['snaps'][key]; X=np.array(S['X'],float); el=np.array(D['el']); A=np.array(D['A'])
    if X.shape[1]==2: X=np.c_[X[:,0],np.zeros(len(X)),X[:,1]]
    zone=set(D['zone']); th=S['temp']; f=np.array(S['f']); buck=set(S['buckled']); rem=set(S['removed']); e0=D['e0']
    temp=np.array([th if e in zone else 20. for e in range(len(el))])
    util=np.where(f>=0,np.abs(f)/(A*mh.ky(temp)/CHI0),np.abs(f)/(A*mh.kc(temp)))
    span=np.ptp(X,axis=0).max(); Amax=A.max()
    pl=pv.Plotter(off_screen=True,window_size=(2000,1500)); pl.set_background('white')
    tubes=[]; ghosts=[]
    for e,(i,j) in enumerate(el):
        rad=span*(0.004+0.007*np.sqrt(A[e]/Amax)); ghosts.append(pv.Line(X[i],X[j]))
        if e==e0 or e in rem: continue
        g=np.array(S['geo'][str(e)],float)
        if g.shape[1]==2: g=np.c_[g[:,0],np.zeros(len(g)),g[:,1]]
        c_=(g[-1]-g[0])/np.linalg.norm(g[-1]-g[0]); chord=g[0]+np.outer((g-g[0])@c_,c_); pts=chord+BOW*(g-chord)
        sp=pv.lines_from_points(pts); t=sp.tube(radius=rad,n_sides=16,capping=False); t['UTIL']=np.full(t.n_points,min(util[e],1.0)); tubes.append(t)
        if e in buck: pl.add_mesh(sp.tube(radius=rad*2.4,n_sides=16),color='#ff2fa0',opacity=0.35)
    pl.add_mesh(pv.merge(ghosts),color='#c8c8c8',line_width=1.0,opacity=0.6)
    pl.add_mesh(pv.merge(tubes),scalars='UTIL',cmap=CMAP,clim=[0,1.0],n_colors=12,smooth_shading=True,ambient=0.25,diffuse=0.75,specular=0.2,show_scalar_bar=False)
    i0,j0=el[e0]; pl.add_mesh(pv.Line(X[i0],X[j0]),color='black',line_width=5)
    zp=np.array([X[k] for e in zone for k in el[e]]); lo=zp.min(0)-0.03*span; hi=zp.max(0)+0.03*span
    box=pv.Box(bounds=(lo[0],hi[0],lo[1],hi[1],lo[2],hi[2])); pl.add_mesh(box,color='#ff7a1a',opacity=0.10); pl.add_mesh(box,color='#ff7a1a',style='wireframe',line_width=1.5,opacity=0.8)
    pl.view_isometric(); pl.camera.azimuth=-25; pl.camera.elevation=12; pl.reset_camera(); pl.camera.zoom(1.05)
    im=np.asarray(pl.screenshot(None,return_img=True)).astype(int); pl.close()
    bg=im[:,8:9,:]; m=np.abs(im-bg).sum(2)>40; m[:,:12]=False; m[:,-12:]=False; m[:6]=False; m[-6:]=False
    ys,xs=np.where(m); pad=20; crops.append((title,im[max(ys.min()-pad,0):ys.max()+pad,max(xs.min()-pad,0):xs.max()+pad]))
n=len(crops); W=6.3; gap=0.12; pw=(W-gap*(n-1))/n; ph=max(pw*c.shape[0]/c.shape[1] for _,c in crops); th=0.22; kb=0.55; H=th+ph+kb
fig=plt.figure(figsize=(W,H))
for k,(title,c) in enumerate(crops):
    x=k*(pw+gap); fig.text(x/W,(H-0.03)/H,title,fontsize=7.5,color=INK,va='top',ha='left')
    ax=fig.add_axes([x/W,kb/H,pw/W,ph/H]); ax.imshow(c.astype(np.uint8),interpolation='none'); ax.axis('off')
cax=fig.add_axes([0.06,0.30/H,0.36,0.07/H]); cb=fig.colorbar(ScalarMappable(norm=BoundaryNorm(np.linspace(0,1,13),12),cmap=CMAP),cax=cax,orientation='horizontal',ticks=np.linspace(0,1,5))
cb.ax.tick_params(labelsize=6.5,length=2,color=MUTED,labelcolor=INK); cb.outline.set_linewidth(0.4); cb.set_label('utilisation $|N|/N_{Rd}$',fontsize=7,labelpad=1.5)
from matplotlib.patches import Rectangle as _R; from matplotlib.lines import Line2D as _L
kax=fig.add_axes([0.5,0.02,0.48,0.45/H]); kax.axis('off')
kax.legend(handles=[_L([],[],color='black',lw=1.2,label='removed member'),_R((0,0),1,1,fc='#ff7a1a',alpha=0.25,ec='#ff7a1a',lw=0.6,label='heated zone'),
                    _L([],[],color='#ff2fa0',lw=3,alpha=0.5,label='buckled (bow x 2.5)')],loc='center',ncol=3,fontsize=6.5,frameon=False,handlelength=1.6,columnspacing=1.0)
fig.savefig(P/f'{OUT}.pdf',dpi=600,bbox_inches='tight',pad_inches=0.02); fig.savefig(P/f'{OUT}.png',dpi=300,bbox_inches='tight',pad_inches=0.02); print('saved',OUT,[c.shape for _,c in crops])
