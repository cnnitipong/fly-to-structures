"""Original 3D schematic of a walking insect with six legs and the Walknet coordination influences (Cruse 1990),
next to the structural analogue: actuated member = leg, members sharing a joint = neighbouring legs."""
import numpy as np
from webstyle import *
from pathlib import Path
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d import proj3d
root=Path(__file__).resolve().parent.parent; P=root/'figures/panels'
class A3(FancyArrowPatch):
    def __init__(s,a,b,**k): super().__init__((0,0),(0,0),**k); s._a,s._b=a,b
    def do_3d_projection(s,renderer=None):
        xs,ys,zs=proj3d.proj_transform(*zip(s._a,s._b),s.axes.M); s.set_positions((xs[0],ys[0]),(xs[1],ys[1])); return min(zs)
def ell(ax,c,r,col,a=1.0,z=5):
    u,v=np.mgrid[0:2*np.pi:28j,0:np.pi:16j]
    ax.plot_surface(c[0]+r[0]*np.cos(u)*np.sin(v),c[1]+r[1]*np.sin(u)*np.sin(v),c[2]+r[2]*np.cos(v),color=col,alpha=a,lw=0,shade=True,rstride=1,cstride=1,zorder=z)
fig=plt.figure(figsize=(6.9,3.5))
ax=fig.add_axes([-0.04,0.12,0.62,0.96],projection='3d',computed_zorder=False)
# body: head, thorax, abdomen (light grey), eyes pink
ell(ax,(1.25,0,0.15),(0.28,0.30,0.26),'#d9d9d7'); ell(ax,(0.25,0,0.15),(0.75,0.36,0.32),'#bdbdbb'); ell(ax,(-1.35,0,0.12),(0.95,0.42,0.34),'#e5e5e3')
for s in (1,-1): ell(ax,(1.40,0.2*s,0.25),(0.11,0.10,0.11),PINK,z=6 if s<0 else 4)
# legs: coxa on thorax, femur up/out, tibia down to the ground (z = -0.9)
X0={1:0.75,2:0.25,3:-0.25}; FOOT={1:(1.75,1.6),2:(0.35,1.8),3:(-1.45,1.65)}
knee={}; foot={}
stance={'L1':1,'R2':1,'L3':1,'R1':0,'L2':0,'R3':0}     # tripod: pink = stance, ink = swing (lifted)
for side,s in (('L',1),('R',-1)):
    for i in (1,2,3):
        n=f'{side}{i}'; c=np.array([X0[i],0.30*s,0.0]); fx,fy=FOOT[i]; up=0 if stance[n] else 0.35
        k=np.array([0.5*(X0[i]+fx),0.62*fy*s,0.42+up]); f=np.array([fx,fy*s,-0.9+up])
        col=PINK if stance[n] else INK
        z=3 if side=='L' else 7
        ax.plot(*zip(c,k),color=col,lw=2.6,solid_capstyle='round',zorder=z); ax.plot(*zip(k,f),color=col,lw=1.8,solid_capstyle='round',zorder=z)
        ax.scatter(*k,s=10,color=INK,depthshade=False,zorder=z); ax.scatter(*f,s=14,color=col,depthshade=False,zorder=z)
        knee[n]=k; foot[n]=f
        dv=(f-c)/np.linalg.norm(f-c); q=f+0.38*dv
        ax.text(q[0],q[1],q[2],n,va='center',fontsize=8,color=INK,ha='center',fontweight='bold',zorder=10)
# ground footprint
gx,gy=np.meshgrid(np.linspace(-2.4,2.2,2),np.linspace(-2.0,2.0,2)); ax.plot_surface(gx,gy,np.full_like(gx,-0.92),color='#f6f6f4',alpha=1.0,lw=0,shade=False,zorder=0)
# Walknet coordination influences between knees, lifted
lift=np.array([0,0,0.30])
def arr(a,b,col,ls,off=0.0,st='-|>',P=None):
    P=knee if P is None else P; L=lift if P is knee else np.array([0,0,0.03])
    p=P[a]+L+np.array([0,off,0]); q=P[b]+L+np.array([0,off,0]); v=q-p; p=p+0.12*v; q=q-0.12*v
    ax.add_artist(A3(p,q,arrowstyle=st,mutation_scale=9,lw=1.2,color=col,ls=ls,zorder=9))
for side in 'LR':
    o=0.16 if side=='L' else -0.16
    arr(f'{side}3',f'{side}2',INK,'-',o+o,P=foot); arr(f'{side}2',f'{side}1',INK,'-',o+o,P=foot)          # rules 1,2: posterior -> anterior
    arr(f'{side}1',f'{side}2',PINK,'-',0,P=foot); arr(f'{side}2',f'{side}3',PINK,'-',0,P=foot)    # rule 3: anterior -> posterior
for i in (1,2,3): arr(f'L{i}',f'R{i}',MUTED,(0,(3,2)),st='<|-|>')
ax.set_xlim(-2.3,2.0); ax.set_ylim(-2.2,2.2); ax.set_zlim(-1.0,1.0); ax.set_box_aspect((4.3,4.4,2.0)); ax.view_init(elev=70,azim=-88); ax.set_proj_type('ortho'); ax.set_axis_off()
fig.text(0.02,0.95,'a',fontsize=10,fontweight='bold')
from matplotlib.lines import Line2D
H=[Line2D([],[],color=PINK,lw=2.4,label='stance leg (tripod)'),Line2D([],[],color=INK,lw=2.4,label='swing leg'),
   Line2D([],[],color=INK,lw=1.2,marker='>',ms=4,label='rules 1, 2: rear to front'),Line2D([],[],color=PINK,lw=1.2,marker='>',ms=4,label='rule 3: front to rear'),
   Line2D([],[],color=MUTED,lw=1.2,ls=(0,(3,2)),label='left to right, both ways')]
fig.legend(handles=H,loc='lower left',bbox_to_anchor=(0.02,0.0),fontsize=6.6,ncol=2,frameon=False,columnspacing=1.0,handlelength=2.0)
# (b) structural analogue: member i (leg) and members within one and two joints
bx=fig.add_axes([0.62,0.20,0.37,0.70]); bx.set_aspect('equal'); bx.axis('off')
nx=5; Xn=np.array([[i,0] for i in range(nx)]+[[i,1] for i in range(nx)],float)
E=[(i,i+1) for i in range(nx-1)]+[(nx+i,nx+i+1) for i in range(nx-1)]+[(i,nx+i) for i in range(nx)]+[(i,nx+i+1) for i in range(nx-1)]
me=E.index((2,nx+2)); hop=lambda e,f: len(set(e)&set(f))>0
h1=[k for k,e in enumerate(E) if k!=me and hop(e,E[me])]; h2=[k for k,e in enumerate(E) if k!=me and k not in h1 and any(hop(e,E[j]) for j in h1)]
for k,(a,b) in enumerate(E):
    c,lw=(PINK,1.8) if k==me else ((INK,1.8) if k in h1 else ((MUTED,1.2) if k in h2 else (LIGHT,0.8)))
    bx.plot(*zip(Xn[a],Xn[b]),color=c,lw=lw,solid_capstyle='round',zorder=3 if k==me else 2)
    m,u=(Xn[a]+Xn[b])/2,(Xn[b]-Xn[a])/np.linalg.norm(Xn[b]-Xn[a]); bx.plot(*zip(m-0.2*u,m+0.2*u),color=c,lw=6.0 if k==me else lw+2.2,solid_capstyle='butt',zorder=4)   # the actuator
bx.scatter(Xn[:,0],Xn[:,1],s=9,color=INK,lw=0,zorder=5)
m=(Xn[2]+Xn[nx+2])/2; bx.text(m[0]+0.02,m[1],'  $i$',fontsize=8,color=PINK,va='center',zorder=6)
bx.set_xlim(-0.3,nx-0.7); bx.set_ylim(-0.35,1.3)
fig.text(0.62,0.95,'b',fontsize=10,fontweight='bold')
H2=[Line2D([],[],color=PINK,lw=1.8,label='member $i$  (leg)'),Line2D([],[],color=INK,lw=1.8,label='one joint away  (adjacent legs)'),
    Line2D([],[],color=MUTED,lw=1.2,label='two joints away'),Line2D([],[],color=LIGHT,lw=0.8,label='not heard'),Line2D([],[],color=MUTED,lw=5,label='actuator (short bar)')]
bx.legend(handles=H2,loc='upper center',bbox_to_anchor=(0.5,-0.02),fontsize=6.6,frameon=False,ncol=1,handlelength=2.2)
save(fig,'figINSECT',P)
