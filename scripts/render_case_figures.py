"""Figures for the first-use edition. Uniform material labels are evaluated by both maps."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
out=Path(__file__).resolve().parents[1]/'paper/figures'
plt.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'stix'})
ref,cur,ink,gray='#12646d','#9b4629','#243540','#62767e'
def save(f,n):f.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.055);plt.close(f)
def arrow(a,p,q,color=ink):a.annotate('',q,p,arrowprops=dict(arrowstyle='-|>',color=color,lw=1.25,shrinkA=0,shrinkB=0,mutation_scale=8))
def bare(a):a.set_aspect('equal');a.axis('off')
# All six panels depict specific unit-J maps, not universal parameter diagrams.
def proj(v):
 x,y,z=v.T;return np.array([.76*x+.65*y,-.29*x+.35*y+.89*z]).T
def cyl(r,t,z):return np.array([r*np.cos(t),r*np.sin(t),z]).T
def sph(r,t,p):return np.array([r*np.sin(t)*np.cos(p),r*np.sin(t)*np.sin(p),r*np.cos(t)]).T
def grid(i,side,t,k):
 if i==0:
  X,Y,Z=(t.T-.5);v=np.stack((X,Y,Z),axis=-1)
  return v@np.diag([1.35,1,1/1.35]) if side else v
 if i in [1,2]:
  A=.72+.55*t[:,0];Y=(t[:,1]-.5)*1.3;Z=t[:,2]-.5
  if i==1:return cyl(np.sqrt(2*A),Y,Z) if side else np.stack([A,Y,Z],1)
  return np.stack([A*A/2,Y,Z],1) if side else cyl(A,Y,Z)
 if i in [3,5]:
  R=.67+.73*t[:,0];th=(t[:,1]-.5)*1.35;Z=t[:,2]-.5
  if side and i==3:R,th=np.sqrt(R*R+.5),th+.65*Z
  if side and i==5:th=th+.96*np.log(R)
  return cyl(R,th,Z)
 R=.72+.46*t[:,0];theta=.62+.85*t[:,1];phi=(t[:,2]-.5)*1.15
 return sph(np.cbrt(R**3+.6) if side else R,theta,phi)
titles=['Affine stretch','Plane to cylinder','Cylinder to plane','Cylinder to cylinder','Sphere to sphere','Logarithmic cylinder']
f,ax=plt.subplots(3,2,figsize=(7.6,5.25));f.subplots_adjust(wspace=.07,hspace=.55,top=.94,bottom=.22,left=.02,right=.98)
for i,a in enumerate(ax.flat):
 bare(a);a.set(xlim=(-2.26,2.26),ylim=(-.81,.82));a.set_title(r'$\mathsf{F}_{'+str(i)+'}$   '+titles[i],size=10.2)
 curves=[]
 for dim in range(3):
  for u in [0,1]:
   for v in [0,1]:
    h=np.empty((55,3));h[:,dim]=np.linspace(0,1,len(h));h[:,(dim+1)%3]=u;h[:,(dim+2)%3]=v
    curves.append((h,False))
 k={0:0,1:1,2:1,3:2,4:1,5:0}[i];h=np.full((120,3),.5);h[:,k]=np.linspace(0,1,len(h));curves.append((h,True))
 xy=[[proj(grid(i,j,t,k)) for t,b in curves] for j in range(2)]
 boxes=[(np.concatenate(g).min(axis=0),np.concatenate(g).max(axis=0)) for g in xy]
 scale=min(1.36/max((hi-lo)[1] for lo,hi in boxes),1.53/max((hi-lo)[0] for lo,hi in boxes))
 for j,g in enumerate(xy):
  shift=np.array([(-1.13,1.13)[j],0]);mid=(boxes[j][0]+boxes[j][1])/2
  if i in [1,2,3,4]:
   e=np.linspace(0,1,34);v=np.concatenate([np.column_stack([np.ones_like(e),e,0*e]),np.column_stack([np.ones_like(e),0*e+1,e]),np.column_stack([np.ones_like(e),1-e,0*e+1]),np.column_stack([np.ones_like(e),0*e,1-e])])
   face=(proj(grid(i,j,v,k))-mid)*scale+shift
   a.fill(*face.T,color=(ref,cur)[j],alpha=.18,linewidth=0,zorder=0)
  for arr,(_,bold) in zip(g,curves):
   a.plot(*((arr-mid)*scale+shift).T,color=(ref,cur)[j],lw=1.8 if bold else .62,alpha=1 if bold else .73)
 arrow(a,(-.19,0),(.19,0))
 if i in [3,5]:
  words={3:('Axial line: fixed $R,\\Theta$','Helix: fixed $r$'),5:('Radial ray: fixed $\\Theta,Z$','Spiral: fixed $z$')}[i]
  for rx,words_i in zip([.24,.76],words):
   a.text(rx,-.06,words_i,ha='center',va='top',transform=a.transAxes,size=8.8,color=ink)


# Plan view on the fixed-height F5 slice, integrated across several radii.
inset=f.add_axes([.13,.015,.74,.115]);bare(inset);inset.set(xlim=(-.3,5.95),ylim=(-.74,.77))
for j in (0,1):
 offset=j*3.16
 def section(r,t):
  th=t+j*.96*np.log(r)
  return offset+r*np.cos(th),r*np.sin(th)
 for r in [.67,1,1.4]:
  ts=np.linspace(-.19,.19,80);inset.plot(*section(r,ts),color=(ref,cur)[j],lw=.6,alpha=.67)
 for t in [-.19,0,.19]:
  rs=np.linspace(.67,1.4,120);inset.plot(*section(rs,t),color=(ref,cur)[j],lw=2.1 if t==0 else .62)
 inset.plot(offset,0,'.',ms=4,color=ink)
 inset.text(offset+.8,-.63,('Material ray','Current spiral')[j],va='top',ha='center',size=8.2)
arrow(inset,(1.78,0),(2.72,0))
inset.text(.5,.97,r'$\mathsf{F}_5$ in axial view',transform=inset.transAxes,ha='center',va='center',size=8.5,color=ink)
save(f,'case_atlas')

from itertools import product
from matplotlib.patches import Polygon
# Oriented unit cube and its real affine image in the same axonometric view.
F=np.array([[1,.36,.23],[0,1,.17],[0,0,1.]])
pr=np.array([[1.,-.61,0],[.075,.39,1.]])
f,axes=plt.subplots(1,3,figsize=(7.35,2.1),gridspec_kw={'width_ratios':[1.25,1,1.25]})
f.subplots_adjust(left=.03,right=.98,bottom=.16,top=.86,wspace=.08)
for j,a in enumerate([axes[0],axes[2]]):
 bare(a);a.set(xlim=(-.77,1.49),ylim=(-.16,1.72))
 def pos(u):return pr@(F@u if j else u)
 c=[ref,cur][j]
 # Camera looks towards -y, +x and +z boundary faces.
 faces=[([(0,0,0),(1,0,0),(1,0,1),(0,0,1)],.14),
        ([(1,0,0),(1,1,0),(1,1,1),(1,0,1)],.28),
        ([(0,0,1),(1,0,1),(1,1,1),(0,1,1)],.46)]
 # Here +y is projected up and left; the visible vertical sides are y=0 and x=0.
 faces[1]=([(0,0,0),(0,1,0),(0,1,1),(0,0,1)],.28)
 for v,alpha in faces:
  a.add_patch(Polygon([pos(np.array(u)) for u in v],fc=c,ec='none',alpha=alpha))
 for u in product((0,1),repeat=3):
  for k in range(3):
   if u[k]:continue
   v=list(u);v[k]=1
   hidden=all(u[i]==(1,1,0)[i] for i in range(3) if i!=k)
   pts=np.array([pos(np.array(u)),pos(np.array(v))])
   a.plot(*pts.T,color=c,ls=(0,(2,2)) if hidden else '-',lw=.8 if hidden else 1.3,alpha=.66 if hidden else 1)
 arrow(a,pos(np.array([0,0,0])),pos(np.array([1,0,0])),c)
 # Outward area normal on the upper face transforms by cof F.
 cent=pos(np.array([.48,.50,1.]))
 normal=np.array([0.,0.,1.])
 if j:normal=np.linalg.det(F)*np.linalg.inv(F).T@normal
 assert np.allclose(normal,np.cross(*(F if j else np.eye(3)).T[:2]))
 assert np.isclose(normal@normal,1)
 tip=cent+.29*(pr@normal)
 arrow(a,cent,tip,ink)
 a.text(tip[0]+.09,tip[1]+.004,[r'$\mathbf{M}$',r'$\mathbf{m}$'][j],color=ink,fontsize=9.0,ha='left',va='bottom')
 a.set_title(['Material element','Current element'][j],fontsize=11,color=c)
 a.text(.5,-.10,[r'Volume $dV$',r'Volume $dv=J\,dV$'][j],transform=a.transAxes,ha='center',fontsize=10)
a=axes[1];a.axis('off');a.set(xlim=(0,1),ylim=(0,1))
for y,txt in [(.78,r'Edge  $\mathbf{F}$'),(.51,r'Area  $\operatorname{cof}\mathbf{F}$'),(.24,r'Volume  $J$')]:
 a.text(.49,y+.045,txt,va='bottom',ha='center',fontsize=10,color=ink);arrow(a,(.12,y),(.88,y))
save(f,'case_cell')
