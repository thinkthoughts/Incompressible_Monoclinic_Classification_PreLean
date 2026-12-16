"""Exact coordinate examples. Orthographic projections are not metric tests in screen pixels.
Requires numpy, matplotlib, scipy and PyMuPDF.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon



OUT=Path(__file__).resolve().parents[1]/'paper'/'figures'
navy='#253c4b'; teal='#24555c'; water='#12646d'; clay='#9b4629'; thin='#91b2b4'; wash='#edf2f3'; gold='#be8937'
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'font.size':10,'axes.linewidth':0})
def patch_boundary(a,b,c,d,N=151):
    return np.vstack([np.c_[np.linspace(a,b,N),np.full(N,c)],np.c_[np.full(N,b),np.linspace(c,d,N)],np.c_[np.linspace(b,a,N),np.full(N,d)],np.c_[np.full(N,a),np.linspace(d,c,N)]])
def grid_segments(bounds,kind,k=1.0):
    a,b,c,d=bounds; x=np.linspace(a,b,350); y=np.linspace(c,d,350); X,Y=np.meshgrid(x,y)
    if kind=='principal': U,V=X,Y
    elif kind=='rotated': U,V=(X+Y)/np.sqrt(2),(-X+Y)/np.sqrt(2)
    elif kind=='exp': U,V=np.exp(k*X)*np.cos(k*Y),np.exp(k*X)*np.sin(k*Y)
    f,ax=plt.subplots()
    segs=[]; mx,my=(a+b)/2,(c+d)/2
    if kind=='principal':u0,v0=mx,my
    elif kind=='rotated':u0,v0=(mx+my)/np.sqrt(2),(-mx+my)/np.sqrt(2)
    else:u0,v0=np.exp(k*mx)*np.cos(k*my),np.exp(k*mx)*np.sin(k*my)
    step=min(np.ptp(U),np.ptp(V))/9
    for j,(F,val) in enumerate([(U,u0),(V,v0)]):
        low,high=F.min(),F.max()
        levels=sorted([val+i*step for i in range(-16,17) if low+1e-8 < val+i*step < high-1e-8])
        C=ax.contour(X,Y,F,levels=levels)
        for lev,cs in zip(C.levels,C.allsegs):
            for s in cs:
                if len(s)>1:segs.append((s,j,abs(lev-val)<1e-9))
    plt.close(f);return segs,np.array([mx,my])
def project(xyz,elev):
    ang=np.deg2rad(elev);xyz=np.asarray(xyz)
    return np.c_[xyz[:,1],-np.sin(ang)*xyz[:,0]+np.cos(ang)*xyz[:,2]]
def draw_grid(ax,bounds,segs,mid,mapfun=None,show_principal=False):
    mapper=mapfun or (lambda z:z)
    boundary=mapper(patch_boundary(*bounds))
    ax.add_patch(Polygon(boundary,closed=True,facecolor=wash,edgecolor=teal,lw=.9,zorder=0))
    for seg,j,hi in sorted(segs,key=lambda t:t[2]):
        z=mapper(seg);ax.plot(z[:,0],z[:,1],color=(water if j==0 else clay) if hi else thin,lw=2.1 if hi else .62,zorder=3 if hi else 1)
    p=mapper(np.array([mid]))[0]
    ax.scatter(*p,s=32,color=gold,edgecolor='white',linewidth=.7,zorder=9)
    if show_principal:
        span=min(bounds[1]-bounds[0],bounds[3]-bounds[2])*.20
        for delta in [[span,0],[0,span]]:
            direction=np.asarray(delta)
            eps=1e-5
            tangent=(mapper(np.array([mid+eps*direction]))[0]-mapper(np.array([mid-eps*direction]))[0])/(2*eps)
            e=p+tangent
            ax.annotate('',e,p,arrowprops=dict(arrowstyle='-|>',color=navy,lw=1.5,linestyle='--'),zorder=7)
    ax.update_datalim(boundary); ax.autoscale_view()
    ax.margins(.07);ax.set_aspect('equal');ax.axis('off')
def conclude(fig,filename):
    fig.savefig(OUT/(filename+'.pdf'),bbox_inches='tight',pad_inches=.035,metadata={'CreationDate':None,'ModDate':None},facecolor='white')
    plt.close(fig)

# Grid contours are sampled on the parameter domain. The meridional
# coordinate and its inverse are evaluated by the half-angle formula.
def torus_functions(R=2.15,r=1.):
    a=np.sqrt((R-r)/(R+r))
    b=2*r/np.sqrt(R*R-r*r)
    return (lambda t:b*np.arctan(a*np.tan(t/2))), (lambda h:2*np.arctan(np.tan(h/b)/a))
def render(torus):
    if torus:
        R=2.15;r=1.
        eta,inv=torus_functions(R,r)
        lo=eta(.06); half=(eta(2.16)-lo)/2
        shift=.37*half; bounds=(-half,half,-half+shift,half+shift)
        def embed(z):
            phi=z[:,0]; t=inv(z[:,1]+half-shift+lo)
            lam=R+r*np.cos(t)
            return project(np.c_[lam*np.cos(phi),lam*np.sin(phi),r*np.sin(t)],55)
        kg=.95/half
    else:
        bounds=(-1.,1.,-1.,1.);kg=1
        def embed(z):
            s,t=z.T
            return project(np.c_[np.cos(s),np.sin(s),t],22)
    fig,axs=plt.subplots(2,2,figsize=(7.2,4.65))
    fig.subplots_adjust(left=.015,bottom=.078,right=.985,top=.914,wspace=.04,hspace=.06)
    for j,k in enumerate(['principal','exp' if torus else 'rotated']):
        seg,mid=grid_segments(bounds,k,kg)
        draw_grid(axs[0,j],bounds,seg,mid,show_principal=j==1)
        title=(['Principal coordinates','Exponential change of grid'] if torus else ['Principal grid','Grid turned through 45°'])[j]
        axs[0,j].set_title(title,fontsize=11.5,fontweight='bold',color=navy,pad=4)
        draw_grid(axs[1,j],bounds,seg,mid,embed,show_principal=j==1)
        foot=(['Meridians and parallels','Varying angle to principal lines'] if torus else ['Circles and generators','Two families of helices'])[j]
        fig.text(.253+.494*j,.024,foot,ha='center',color=teal,fontsize=11)
    conclude(fig,'torus_charts' if torus else 'cylinder_charts')
if __name__=='__main__':
    render(False);render(True)
