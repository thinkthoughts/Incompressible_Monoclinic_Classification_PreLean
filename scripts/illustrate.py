"""Geometry plates. All components are in Cartesian coordinates before projection."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import to_rgb
import numpy as np
from numpy import sin,cos,sqrt,pi,linspace as ls
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'mathtext.fontset':'dejavusans','pdf.fonttype':42})
D=Path(__file__).resolve().parents[1]/'paper'/'figures'
D.mkdir(parents=True,exist_ok=True)
navy='#15364b'; blue='#00787b'; red='#c44823'; gold='#915e09'; mid='#517482'
sea='#dff2ed'; sand='#fff0da'; lil='#e8eafa'; grey='#edf3f6'
def canvas(w,h):
    fig,ax=plt.subplots(figsize=(w,h))
    fig.subplots_adjust(left=0,right=1,top=1,bottom=0)
    ax.set(xlim=(0,w),ylim=(0,h),aspect='equal');ax.axis('off')
    return ax
def save(a,name):
    a.figure.savefig(D/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(a.figure)
def label(a,x,y,s,c=navy,size=10,b=False,**kw):
    a.text(x,y,s,va='center',ha='center',fontsize=size,color=c,weight=('bold' if b else 'normal'),**kw)
def arrow(a,p,t,c=mid,w=1.35,ms=10):
    a.annotate('',xy=t,xytext=p,arrowprops=dict(arrowstyle='-|>',color=c,lw=w,mutation_scale=ms,shrinkA=0,shrinkB=0),zorder=7)

def view(theta,el):
    return np.array([[-sin(theta),cos(theta),0],[-sin(el)*cos(theta),-sin(el)*sin(theta),cos(el)]])
def line(a,p,c=mid,lw=.6,**kw):a.plot(*np.asarray(p).T,c=c,lw=lw,**kw)
def mesh(a,f,u,v,cc=sea,lc=mid):
    for j in range(len(v)-1):
        p=np.array([f(t,v[j]) for t in u]+[f(t,v[j+1]) for t in u[::-1]])
        a.fill(*p.T,color=cc,lw=0)
    for vs in v:line(a,[f(t,vs) for t in u],lc,.53)
    for us in u[::max(1,len(u)//9)]:line(a,[f(us,t) for t in v],lc,.53)
def unit(p):return np.array(p)/np.linalg.norm(p)
def pair(a,p,v,w,s=.27):
    for vec,c in [(v,blue),(w,red)]:arrow(a,p,p+s*vec,c,1.8,9)
    a.scatter(*p,color=navy,s=5,zorder=9)
def geometry():
    a=canvas(8,3.28)
    label(a,4,3.09,"Carrying a normal line through a shear",navy,12.4,True)
    p=view(-1.12,.58)
    for i,x in enumerate([2,6]):
        F=np.array([[1,.3,.65],[0,1,0],[0,0,1]]) if i else np.eye(3)
        base=np.array([x-.16,1.1])
        def f(u,v):return base+p@F@[u,v,0]
        mesh(a,f,ls(-1.18,1.18,28),ls(-.85,.85,8))
        line(a,[base+p@z for z in [[-.19,0,0],[-.19,0,.19],[0,0,.19]]],navy,1.)
        pair(a,base,p@F@[1,0,0],p@F@[.4,sqrt(.84),0],1.15)
        for j,(w,nm,c) in enumerate([([1,0,0],['$N_1$','$a_1$'][i],blue),([.4,sqrt(.84),0],['$N_2$','$a_2$'][i],red),([0,0,1],['$N$','$n$'][i],navy)]):
            if j==2:arrow(a,base,base+p@w*1.36,navy)
            label(a,*(base+1.41*p@F@w if j<2 else base+1.58*p@w),nm,c,11)
        if i:
            arrow(a,base,base+p@F@[0,0,1]*1.37,gold)
            label(a,*(base+p@F@[0,0,1]*1.57),'$FN$',gold,11)
        label(a,x-1.31,1.99,['$P_0$','$P$'][i],navy,11)
        label(a,x,.13,['Reference plane','Current plane'][i],navy,10,True)
    arrow(a,(3.74,1.42),(4.26,1.42));save(a,'directors')
    a=canvas(8,2.64)
    for i,x in enumerate([1.27,4,6.73]):
        p=view(-1.15,.48)
        f=lambda u,v:np.array([x,1.16])+p@[u,v,.41*(u*u+(i-1)*v*v)]
        mesh(a,f,ls(-.93,.93,37),ls(-.93,.93,13))
        line(a,[f(u,0) for u in ls(-.93,.93,31)],blue,2.05)
        line(a,[f(0,v) for v in ls(-.93,.93,31)],red,2.05)
        arrow(a,f(0,0),f(0,0)+[0,.92],navy)
        label(a,x,.18,[r'$\Gamma <0$',r'$\Gamma =0$',r'$\Gamma >0$'][i],navy,12)
    save(a,'curvature')
    a=canvas(8,2.87)
    for i,x in enumerate([1.25,4,6.68]):
        def f(u,v):
            if i==2:return np.array([x+1.18*(np.exp(u)*cos(v)-1.14),1.55+1.18*np.exp(u)*sin(v)])
            return np.array([x+1.18*(u+(.45*v if i==0 else 0)),1.55+1.18*v])
        mesh(a,f,ls(-.57,.57,73),ls(-.57,.57,13))
        U=V=.19
        line(a,[f(u,V) for u in ls(-.57,.57,60)],blue,1.6)
        line(a,[f(U,v) for v in ls(-.57,.57,60)],red,1.6)
        q=f(U,V)
        d1,d2=1.18*.33*(np.exp(U)*np.array([[cos(V),sin(V)],[-sin(V),cos(V)]]) if i==2 else np.array([[1.,0],[.45 if i==0 else 0,1.]]))
        for dx in [d1,d2]:
            arrow(a,q,q+dx,'white',4.1,14)
            arrow(a,q,q+dx,navy,2.1,11)
        if i:
            e,g=d1*.24,d2*.24
            a.plot(*(np.array([q+e,q+e+g,q+g]).T),color=navy,lw=1.2,zorder=9)
        a.scatter(*q,c=gold,edgecolors="white",s=33,zorder=10)
        label(a,x,.16,['Sheared grid','Square grid','Conformal image'][i],navy,11,True)
    save(a,'coordinates')
geometry()

def profiles():
    a=canvas(8,3.58)
    label(a,4,3.36,'Rigid placement  —  Three admissible material geometries',navy,14,True)
    p=view(-1.21,.47)
    for j,x in enumerate([1.3,4,6.7]):
        org=np.array([x,1.57])
        def f(u,v,w):return org+p@[u,v,w]
        if j==0:
            for z in [-.73,0,.73]:
                mesh(a,lambda u,v:f(u,v,z),ls(-.91,.91,19),ls(-.52,.52,5))
                c=z*1.4
                pair(a,f(-.19,-.1,z),p@[cos(c),sin(c),0],p@[cos(c+pi/2),sin(c+pi/2),0],.62)
        elif j==1:
            p2=view(-pi/2,1.03)
            pt=lambda u,v:org+p2@[u*cos(v),u*sin(v),0]
            mesh(a,pt,ls(.19,1.13,10),ls(0,2*pi,41))
            for t in ls(0,pi*2,10)[:-1]:
                line(a,[pt(r,t+.56*np.log(r)) for r in ls(.2,1.12,47)],blue,1.35)
                line(a,[pt(r,t-(1/.56)*np.log(r)) for r in ls(.2,1.12,47)],red,1)
        else:
            for r in [.76,.56]:
                ff=lambda u,v:f(r*cos(u),r*sin(u),v)+np.array([.65 if r==.76 else -.55,0])
                mesh(a,ff,ls(-2.37,-.44,37),ls(-.88,.88,8),sea if r>.7 else sand)
                for t in [-2.17,-1.38,-.75]:
                    for z in [-.61,.04]:
                        def vel(b):return p@[-sin(t)*cos(b),cos(t)*cos(b),sin(b)]
                        pair(a,ff(t,z),vel(3*r-1.9),vel(3*r-1.9+pi/2),.32)
        label(a,x,.17,['P   /   parallel planes','Q   /   polar inclinations','R   /   coaxial layers'][j],navy,11.7,True)
    save(a,'textures')
    a=canvas(8,3.15)
    for x in [.35,4.23]:
        arrow(a,(x,.49),(x+.55,.49),navy)
        arrow(a,(x,.49),(x,1.04),navy)
        label(a,x+.65,.47,r'$\xi$',navy,12)
        label(a,x,1.18,r'$\eta$',navy,12)
    for y in ls(.68,2.52,5):
        line(a,[(1.19,y),(3.53,y)],mid,.66)
        for x in [1.25,2.05,2.85]:arrow(a,(x,y),(x+.54,y),blue,1.8)
    O=np.array([6.24,1.61])
    for t0 in ls(0,2*pi,13)[:-1]:
        v=np.array([cos(t0),sin(t0)])
        line(a,[O+r*v for r in [.1,1.19]],mid,.62)
        arrow(a,O+.45*v,O+1.11*v,blue,1.65)
    a.scatter(*O,color=gold,s=24,zorder=9)
    label(a,6.50,1.80,r'$z_c$',navy,11,bbox=dict(facecolor="white",edgecolor="none",pad=.5))
    label(a,2,.16,'Parallel pressure directions',navy,11,True)
    label(a,6.1,.16,r'Radial directions   $\sigma=+1$',navy,11,True)
    save(a,'directions')

profiles()

def bend():
    a=canvas(8,3.86)
    label(a,4,3.65,"Follow one layer through the bend",navy,12.4,True)
    for i,x in enumerate([1.88,6.12]):
        def body(u,v,w):
            if i:
                r=np.sqrt(2.25+3*w)
                return np.array([r*np.cos(u),r*np.sin(u),v])
            return np.array([w,1.5*u,v])
        P=view(-.58,.48)
        def f(u,v,w):return np.array([x,1.77])+.94*P@(body(u,v,w)-[1.18*i,0,0])
        mesh(a,lambda u,t:f(-.89,u,t),ls(-.82,.82,19),ls(-.33,.33,6),lil)
        mesh(a,lambda u,t:f(u,.82,t),ls(-.89,.89,55),ls(-.33,.33,6),grey)
        mesh(a,lambda u,t:f(u,t,.33),ls(-.89,.89,55),ls(-.82,.82,9),sand if i else sea)
        for u in [-.77,-.28,.18,.57]:
            for v in [-.64,-.15,.36]:
                def vel(th):
                    R=sqrt(2.25+3*.33)
                    e=np.array([-R*sin(u)/1.5,R*cos(u)/1.5,0.]) if i else np.array([0.,1.,0.])
                    return .94*(P@(cos(th)*e+np.array([0.,0.,sin(th)])))
                pair(a,f(u,v,.33),vel(.18),vel(1.24),.345)
        a.scatter(*f(-.28,-.15,.33),facecolors="none",edgecolors=gold,s=72,zorder=10)
        label(a,x,.375,['Reference block','Current sector'][i],navy,11,True)
        start=f(-.89,.82,-.33);end=f(-.89,.82,.33)
        shift=np.array([-.11,.23])
        for pt in [start,end]:line(a,[pt,pt+shift],mid,.7)
        arrow(a,start+shift,end+shift,navy,1.1,8)
        label(a,*((start+end)*.5+shift+[0,.335]),['thickness','radial depth'][i],navy,10.6)
        pt=f(.89,-.82,.33)+[.23,0.]
        arrow(a,pt,pt+[0,.71],navy,1.1,8)
        label(a,*(pt+[.16,.36]),'axial',navy,10,rotation=90)
    for xt,txt,c in [(2.53,'first mark',blue),(4.27,'second mark',red)]:
        arrow(a,(xt,.107),(xt+.36,.107),c,1.6,9)
        label(a,xt+1.00,.107,txt,c,10.4)
    arrow(a,(3.6,1.66),(4.22,1.66),navy,1.6)
    save(a,'bend')
bend()
