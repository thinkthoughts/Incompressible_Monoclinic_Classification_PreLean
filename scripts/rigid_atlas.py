"""Illustrative actual oblique markings; a single proper rotation maps every point
and line element. Translation omitted in the paired presentation. Not a proof."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
N='#173a4d'; teal='#006F70'; rust='#AD3C1E'; grid='#7ba2ac'
t=np.deg2rad(24); u=np.deg2rad(17)
Q=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])@np.array([[1,0,0],[0,np.cos(u),-np.sin(u)],[0,np.sin(u),np.cos(u)]])
# orthographic projection: horizontal and vertical views, fixed across columns
az=-.96; elev=.62
P=np.array([[-np.sin(az),np.cos(az),0],[-np.sin(elev)*np.cos(az),-np.sin(elev)*np.sin(az),np.cos(elev)]])
fig,axs=plt.subplots(3,2,figsize=(9.1,8.7),gridspec_kw={'hspace':.2,'wspace':.04})
def project(a,R): return np.asarray(a)@R.T@P.T
def line(ax,pts,R,**kw):
 z=project(pts,R);ax.plot(z[:,0],z[:,1],**kw)
def face(ax,pts,R,fc,edge=True):
 ax.add_collection(PolyCollection([project(pts,R)],facecolors=[fc],edgecolors=[grid] if edge else 'none',linewidths=.55,alpha=.67,zorder=1))
def marks(ax,p,v,w,R,chosen=False):
 assert np.isclose(np.linalg.norm(v),1) and np.isclose(np.linalg.norm(w),1)
 assert 0<abs(np.dot(v,w))<1
 assert np.allclose(np.cross(R@v,R@w),R@np.cross(v,w))
 z=project(p,R)
 for V,c in [(v,teal),(w,rust)]:
  h=project(np.array(p)+.37*np.array(V),R)
  ax.annotate('',h,z,arrowprops={'arrowstyle':'-|>','lw':1.65,'color':c,'shrinkA':0,'shrinkB':0,'mutation_scale':9},zorder=8)
 if chosen:
  if np.isclose(p[2],.67):
   for v0,index,color in ((v,'1',teal),(w,'2',rust)):
    label(ax,np.array(p)+.37*np.array(v0),R,index,(5,2) if index=='1' else (-4,4),color)
  ax.scatter(*z,edgecolors=N,facecolors='white',s=29,linewidth=1.15,zorder=10)
 else:ax.scatter(*z,c=N,s=6,zorder=10)
def label(ax,p,R,msg,shift=(0,0),colour=N):
 ax.annotate(msg,project(p,R),xytext=shift,textcoords='offset points',size=10,color=colour,
             va='center',ha='center',zorder=15,annotation_clip=False,bbox=dict(fc='white',ec='none',pad=.25,alpha=.91))
def vector(ax,p,w,R):
 x=project(p,R);y=project(np.array(p)+.5*np.array(w),R)
 ax.annotate('',y,x,arrowprops={'arrowstyle':'-|>','lw':1.5,'color':N,'shrinkA':0,'shrinkB':0,'mutation_scale':10},zorder=7)
 label(ax,np.array(p)+.5*np.array(w),R,'$N$' if np.allclose(R,np.eye(3)) else '$n$',(-11,4) if np.allclose(R,np.eye(3)) and np.allclose(p,[-.90,-.64,0]) else (-6,4))

def pair_plane(A,B):
 return [np.cos(A),np.sin(A),0],[np.cos(B),np.sin(B),0]
def plane(ax,R,z):
 x=np.linspace(-1,1,8); y=np.linspace(-.79,.79,7)
 face(ax,[[-1,-.79,z],[1,-.79,z],[1,.79,z],[-1,.79,z]],R,'#e5f2f0')
 for X in x:line(ax,[[X,-.79,z],[X,.79,z]],R,c=grid,lw=.52,alpha=.85)
 for Y in y:line(ax,[[-1,Y,z],[1,Y,z]],R,c=grid,lw=.52,alpha=.85)
def cyl(ax,R,r,off=0):
 th=np.linspace(-2.2,-.23,45); zs=np.linspace(-.76,.76,6)
 for a,b in zip(th[:-1],th[1:]):
  face(ax,[[r*np.cos(a),r*np.sin(a),-.76],[r*np.cos(b),r*np.sin(b),-.76],[r*np.cos(b),r*np.sin(b),.76],[r*np.cos(a),r*np.sin(a),.76]],R,'#e5f2f0' if r>1 else '#fff0d9',False)
 for z in zs:line(ax,[[r*np.cos(a),r*np.sin(a),z] for a in th],R,c=grid,lw=.62)
 for a in th[::7]:line(ax,[[r*np.cos(a),r*np.sin(a),-.76],[r*np.cos(a),r*np.sin(a),.76]],R,c=grid,lw=.55)
def polar(ax,R,z):
 th=np.linspace(0,2*np.pi,65); rr=np.linspace(.28,1.12,5)
 for a,b in zip(th[:-1],th[1:]):face(ax,[[.28*np.cos(a),.28*np.sin(a),z],[1.12*np.cos(a),1.12*np.sin(a),z],[1.12*np.cos(b),1.12*np.sin(b),z],[.28*np.cos(b),.28*np.sin(b),z]],R,'#e5f2f0',False)
 for r in rr:line(ax,[[r*np.cos(a),r*np.sin(a),z] for a in th],R,c=grid,lw=.53)
 for a in th[::4]:line(ax,[[.28*np.cos(a),.28*np.sin(a),z],[1.12*np.cos(a),1.12*np.sin(a),z]],R,c=grid,lw=.53)
for j,R in enumerate([np.eye(3),Q]):
 for i in range(3):
  ax=axs[i,j];ax.set_aspect('equal');ax.set(xlim=(-1.67,1.67),ylim=(-1.63,1.54));ax.axis('off')
  if i==0:
   for k,z in enumerate([-.67,0,.67]):
    plane(ax,R,z)
    a=.15+.31*k;b=1.05+.49*k;v,w=pair_plane(a,b)
    for x,y in [(-.46,-.12),(.38,.15)]:marks(ax,[x,y,z],v,w,R,k==2 and x<0)
    if k!=1:label(ax,[1,.79,z],R,'$s_1$' if k==0 else '$s_2$',(9,0))
   vector(ax,[-.90,-.64,0],[0,0,1],R)
  elif i==1:
   # two coaxial arcs on same axis; marks stay on their own shell
   for k,r in enumerate([.65,1.13]):
    cyl(ax,R,r)
    a=.14+.33*k;b=1.20+.51*k
    for phi in [-1.86,-.65]:
     er=np.array([np.cos(phi),np.sin(phi),0]); et=np.array([-np.sin(phi),np.cos(phi),0]); ez=np.array([0,0,1])
     for z in [-.32,.23]: marks(ax,r*er+z*ez,np.cos(a)*et+np.sin(a)*ez,np.cos(b)*et+np.sin(b)*ez,R,k==1 and phi==-.65 and z==.23)
    e=np.array([np.cos(-2.2),np.sin(-2.2),0])
    p=np.array([0,0,.76])
    line(ax,[p,p+r*e],R,c=N,lw=1.1,zorder=5)
    ax.scatter(*project(p+r*e,R),c=N,s=13,zorder=7)
    label(ax,p+r*e,R,'$R_1$' if k==0 else '$R_2$',(-3,8))
   line(ax,[[0,0,-.92],[0,0,1.18]],R,c=N,lw=.9,ls='--')
   label(ax,[0,0,1.18],R,'axis',(11,3))
   vector(ax,1.13*e-.29*ez,e,R)
  else:
   for z in [-.54,.54]:
    polar(ax,R,z)
    for phi in [-2.30,-.78,.79,2.34]:
     er=np.array([np.cos(phi),np.sin(phi),0]); et=np.array([-np.sin(phi),np.cos(phi),0])
     a=.36;b=1.18
     marks(ax,.78*er+[0,0,z],np.cos(a)*er+np.sin(a)*et,np.cos(b)*er+np.sin(b)*et,R,phi==-.78 and z>0)
     if (phi==-.78 and z>0) or (phi==2.34 and z<0):
      base=.78*er+[0,0,z]
      line(ax,[base,base+.63*er],R,c='#986311',lw=1.45,zorder=6)
      line(ax,[base+.26*(np.cos(t)*er+np.sin(t)*et) for t in np.linspace(0,b,26)],R,c='#986311',lw=1,zorder=7)
   vector(ax,[-1.06,-.28,.54],[0,0,1],R)
   line(ax,[[0,0,-.83],[0,0,.86]],R,c=N,lw=.9,ls='--')
for i,text in enumerate(['P  •  Parallel planes','R  •  Coaxial shells','Q  •  Fixed polar inclinations']):
 axs[i,0].text(-1.64,1.43,text,va='bottom',ha='left',fontsize=11.5,color=N,fontweight='bold')
for j,text in enumerate(['Reference configuration','Current configuration']):
 axs[0,j].text(0,1.82,text,ha='center',va='bottom',fontweight='bold',fontsize=12,color=N)
for i,(l,r) in enumerate([('Inclinations depend on signed distance','Same inclinations on carried planes'),('Inclinations depend on shell radius','Same inclinations on carried shells'),('Two constant angles to radius','Same two fixed polar inclinations')]):
 axs[i,0].text(0,-1.61,l,ha='center',fontsize=10,color=N)
 axs[i,1].text(0,-1.61,r,ha='center',fontsize=10,color=N)
fig.suptitle('One rigid motion of the two material lines',fontsize=15.8,color=N,fontweight='bold',y=.986)
fig.text(.16,.025,"Teal   1",ha='center',color=teal,fontsize=11,fontweight="bold")
fig.text(.32,.025,"Rust   2",ha='center',color=rust,fontsize=11,fontweight="bold")
fig.text(.665,.025,"Ring  •  same material point",ha='center',color=N,fontsize=11)
fig.subplots_adjust(left=.04,right=.96,bottom=.073,top=.882)
assert np.allclose(Q.T@Q,np.eye(3)) and np.isclose(np.linalg.det(Q),1)
fig.savefig(Path(__file__).resolve().parents[1]/'paper/figures/rigid_atlas.pdf',facecolor='white',metadata={'CreationDate':None})
