#!/usr/bin/env python3
"""Vector plates: actual maps and complex-step tangents of their analytic parametrizations.
The translucent rectangle is a tangent plane patch at one material mark, not a finite curved leaf.
The derivative is evaluated by complex step on the real analytic maps.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from plate_fonts import pin
pin(10,6)
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import FancyArrowPatch
from matplotlib import rcParams
PTH=Path(__file__).resolve().parents[1]/'paper/figures'
PTH.mkdir(exist_ok=True)
rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','pdf.fonttype':42,'font.size':10,'axes.unicode_minus':False})
TEAL='#006F70'; RUST='#AD3C1E'; NAVY='#22384F'; SLATE='#8CA1AC'; GOLD='#986311'; WASH='#E8EEF0'
# Oblique projection: z upright, two independent horizontal coordinates.
DEFAULT=np.array([[.83,-.55,0],[.31,.46,.83]])
# coordinates (t,u,v): transverse coordinate, two intrinsic coordinates
# select a reference map and actual current map. Unit tangents at mark follow the reference metric.
def cyl(r,theta,z):return np.array([r*np.cos(theta),r*np.sin(theta),z])
def sphere(r,theta,phi):return np.array([r*np.sin(phi)*np.cos(theta),r*np.sin(phi)*np.sin(theta),r*np.cos(phi)])
D={
'F0_shell':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:cyl(1.22*t,u,v/1.22**2),(1.05,1.55),(-.60,.60),(-.55,.55),(1.3,.06,0),'cylinder with two marks','tangent to the shell'),
'F0_polar':(lambda t,u,v:cyl(u,v,t),lambda t,u,v:cyl(1.22*u,v,t/1.22**2),(-.55,.55),(1.05,1.55),(-.60,.60),(0,1.3,.06),'horizontal polar pair','equal lateral stretches'),
'F1':(lambda t,u,v:np.array([t,u,v]),lambda t,u,v:cyl(np.sqrt(2*t+2.1),u+.15,v+.18*u),(-.35,.35),(-.60,.60),(-.55,.55),(0,.06,0),'plane layers','cylindrical layers'),
'F2':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:np.array([t*t/2,u,v+.25*u]),(1.05,1.55),(-.60,.60),(-.55,.55),(1.3,.06,0),'cylindrical layers','plane layers'),
'F3':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:cyl(t,u+.52*v,v),(1.05,1.55),(-.52,.52),(-.6,.6),(1.3,.06,0),'cylindrical layers','twisted cylindrical layers'),
'F4':(lambda t,u,v:sphere(t,u,v),lambda t,u,v:sphere((t**3+1.25)**(1/3),u,v),(1.05,1.55),(-.52,.52),(1.05,2.05),(1.3,.06,1.57),'spherical layers','spherical layers (trial)'),
'F5':(lambda t,u,v:cyl(u,v,t),lambda t,u,v:cyl(u,1.16*v+.85*np.log(u/1.3),t/1.16),(-.35,.35),(1.05,1.55),(-.6,.6),(0,1.3,.06),'horizontal polar planes','horizontal polar planes'),
'F0':(lambda t,u,v:np.array([u,v,t]),lambda t,u,v:np.array([1.25*u,.8*v,t]),(-.35,.35),(-.62,.62),(-.56,.56),(0,.06,0),'plane layers','plane layers'),
'F5_zero':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:cyl(t,1.16*u,v/1.16),(1.05,1.55),(-.60,.60),(-.6,.6),(1.3,.06,0),'cylinder-tangent alternative','zero logarithmic shear')}

def jac(f,x):
    return np.column_stack([np.imag(f(*(x+1j*1e-24*np.eye(3)[k])))/1e-24 for k in range(3)])

def tag(ax,p,q,j):
    # A number beyond each tip, on an opaque ground, also identifies the line in monochrome.
    direction=q-p
    v=direction/np.linalg.norm(direction)
    ax.annotate(str(j+1),xy=q,xytext=6.1*v,textcoords='offset points',ha='center',va='center',
                c=(TEAL,RUST)[j],fontsize=8.6,weight='bold',zorder=20,annotation_clip=False,
                bbox=dict(boxstyle='circle,pad=.03',facecolor='white',edgecolor='none'))
def make(key,data):
    P=DEFAULT
    if key=="F4": P=np.array([[.72,.69,0],[-.42,.44,.79]])
    if key in ("F0","F5","F0_polar","F0_shell"): P=np.array([[.80,.60,0],[-.36,.48,.77]])
    f,g,tlim,ulim,vlim,x,l1,l2=data; x=np.array(x,float)
    A=jac(f,x); B=jac(g,x); F=B@np.linalg.inv(A)
    # orientation is consistent with tangent order; normalization of pushed normal is explicit.
    U=A[:,1]/np.linalg.norm(A[:,1]); V=A[:,2]-U*np.dot(U,A[:,2]); V/=np.linalg.norm(V)
    N=np.cross(U,V)
    N1=np.cos(.22)*U+np.sin(.22)*V; N2=np.cos(1.10)*U+np.sin(1.10)*V
    a1=F@N1; a2=F@N2; n=np.linalg.solve(F.T,N); n/=np.linalg.norm(n)
    assert abs(np.linalg.det(F)-1)<1e-12,(key,np.linalg.det(F))
    assert np.max(np.abs([np.dot(n,a1),np.dot(n,a2)]))<1e-12
    # Compact paired grid: the page width and text sizes are retained.
    # Reference/current columns remain aligned; the upper and lower views meet closely.
    fig=plt.figure(figsize=(6.45,3.30 if key.startswith('F0') else 3.73))
    grid=np.array([[fig.add_axes([.010,.434,.48,.394]),fig.add_axes([.510,.434,.48,.394])],
                   [fig.add_axes([.010,.145,.48,.254]),fig.add_axes([.510,.145,.48,.254])]])
    titles={
    'F1':('Family 1  —  Bending a block with plane markings','Planes at fixed X','Cylinders at fixed r','Reference pair at two depths'),
    'F2':('Family 2  —  Opening a sector with shell markings','Cylinders at fixed R','Planes at fixed x','Reference pair on two shells'),
    'F3':('Family 3  —  Cylindrical torsion with shell markings','Cylinders at fixed R','Grid twists on a cylinder','Reference pair on two shells'),
    'F4':('Family 4  —  Spherical layers exclude the trial pair','Spherical shell at fixed R','Spherical shell at fixed r','Positive curvature rules out a parallel pair'),
    'F5':('Family 5  —  Logarithmic shear with polar markings','Planes at fixed Z','Planes at fixed z','Same reference angles to the radius'),
    'F5_zero':('Family 5  —  Shell markings at zero logarithmic shear','Cylinders at fixed R','Cylinders at fixed r','Reference pair on two shells'),
    'F0':('Family 0  —  Affine stretch with parallel plane markings','Planes at fixed Z','Planes at fixed z','Reference pair at two heights'),
    'F0_shell':('Family 0  —  Equal lateral stretches with shell markings','Cylinders at fixed R','Cylinders at fixed r','Reference pair on two shells'),
    'F0_polar':('Family 0  —  Equal lateral stretches with polar markings','Planes at fixed Z','Planes at fixed z','Same reference angles to the radius')}
    hd,left,right,note=titles[key]
    compact=key in ('F0_shell','F0_polar')
    if not compact:fig.text(.5,.993,hd,ha='center',va='top',weight='bold',size=11.45,color=NAVY)
    for xc,a0,tit in zip([.245,.755],['Reference configuration','Current configuration'],[left,right]):
        if compact:
            typ='Shell' if key=='F0_shell' else 'Polar'
            fig.text(xc,.906,typ+'   /   '+a0.split()[0],ha='center',va='top',size=11.4,weight='bold',color=NAVY)
            continue
        fig.text(xc,.917,a0,ha='center',va='top',size=10.35,weight='bold',color=TEAL)
        fig.text(xc,.859,tit,ha='center',va='top',size=9.65,color=NAVY)
    axes=grid[0]
    # Separate schematic continuations, in the appropriate local reference basis.
    if key!='F4':
        for j,rot in enumerate([0,0 if key in ('F5','F0_polar') else .57]):
            inset=fig.add_axes([.079+.73*j,.051,.107,.098])
            inset.set(xlim=(-.45,1.48),ylim=(-.22,1.20)); inset.axis('off');inset.set_aspect('equal')
            inset.plot([-.31,1.4],[0,0],color=SLATE,lw=.9)
            for th,col,sty in [(.22,TEAL,'-'),(1.10,RUST,'-')]:
                # At the second layer the two inclinations may change independently.
                if col==RUST and rot:th-=.25
                assert 0<.88-(.25 if rot else 0)<np.pi/2
                inset.plot([0,np.cos(rot+th)],[0,np.sin(rot+th)],lw=1.58,color=col,ls=sty,marker='o' if col==TEAL else 's',ms=3.4,markevery=[1])
            inset.scatter(0,0,c=NAVY,s=8,zorder=9)
    fig.text(.5,.086,note,ha='center',color=RUST if key=='F4' else TEAL,size=9.7,weight='bold')

    for ax,h,vs,normal,title in zip(axes,[f,g],[(N1,N2),(a1,a2)],[N,n],[l1,l2]):
        center=h(*x); tc=x[0]
        # wireframe of the three layer levels, selected face has a transparent polygon fill
        for t in [tlim[0],tlim[1],tc]:
            selected=t==tc
            lines=[]
            for u in np.linspace(*ulim,7): lines.append(np.array([P@h(t,u,v) for v in np.linspace(*vlim,70)]))
            for v in np.linspace(*vlim,6): lines.append(np.array([P@h(t,u,v) for u in np.linspace(*ulim,70)]))
            if selected:
                poly=np.array([P@h(t,u,vlim[0]) for u in np.linspace(*ulim,70)]+[P@h(t,ulim[1],v) for v in np.linspace(*vlim,70)]+[P@h(t,u,vlim[1]) for u in np.linspace(*ulim,70)[::-1]]+[P@h(t,ulim[0],v) for v in np.linspace(*vlim,70)[::-1]])
                ax.add_collection(PolyCollection([poly],facecolor=SLATE,edgecolor='none',alpha=.085,zorder=1))
            ax.add_collection(LineCollection(lines,colors='#596F87' if selected else SLATE,linewidths=.56 if selected else .4,alpha=.8 if selected else .46,zorder=2 if selected else .8))
        for u in [ulim[0],ulim[1]]:
            for v in [vlim[0],vlim[1]]: ax.plot(*np.array([P@h(t,u,v) for t in np.linspace(*tlim,40)]).T,c=SLATE,lw=.45,alpha=.7,zorder=.9)
        # tangent parallelogram spanned by images of the same two reference unit tangents
        Us,Vs=(U,V) if h is f else (F@U,F@V)
        quad=np.array([P@(center+.22*(s*Us+t*Vs)) for s,t in [(-1,-1),(1,-1),(1,1),(-1,1)]])
        ax.add_collection(PolyCollection([quad],facecolor='#F5B635',edgecolor=GOLD,alpha=.58,linewidth=.8,zorder=3))
        p=P@center
        if key in ('F0_shell','F0_polar'):
            ax.annotate('',xy=(-.09,.71),xytext=(-.09,.26),xycoords='axes fraction',arrowprops=dict(arrowstyle='-|>',color=NAVY,lw=1.15))
            ax.text(-.09,.73,r'$E_Z$' if h is f else r'$e_z$',transform=ax.transAxes,color=NAVY,ha='center',fontsize=10)
        for j,(v,col) in enumerate(zip(vs,[TEAL,RUST])):
            end=p+.42*(P@v)
            ax.add_patch(FancyArrowPatch(p,end,arrowstyle='-|>',mutation_scale=10,color=col,lw=1.65,shrinkA=0,shrinkB=0,zorder=6))
            tag(ax,p,end,j)
        ax.add_patch(FancyArrowPatch(p,p+.38*(P@normal),arrowstyle='-|>',mutation_scale=9,color=NAVY,lw=1.25,zorder=5))
        ax.scatter(*p,facecolors='white',edgecolors=NAVY,s=25,lw=1.2,zorder=7); ax.autoscale(); ax.margins(.065); ax.set_aspect('equal');ax.axis('off')
    # Match physical projected scales across the two bodies. Independent
    # autoscaling (as in Edition 06) makes arrow lengths across bodies unreliable.
    bounds=[(ax.get_xlim(),ax.get_ylim()) for ax in axes]
    xspan=max(b[0][1]-b[0][0] for b in bounds)
    yspan=max(b[1][1]-b[1][0] for b in bounds)
    if key in ('F0_polar','F0_shell'):
        # One view and one metric scale for all four upper panels.
        assert xspan<3.65 and yspan<2.35,(key,xspan,yspan)
        xspan,yspan=3.65,2.35
    for ax,(xb,yb) in zip(axes,bounds):
        xc=sum(xb)/2; yc=sum(yb)/2
        ax.set_xlim(xc-xspan/2,xc+xspan/2); ax.set_ylim(yc-yspan/2,yc+yspan/2)
    fig.canvas.draw()
    scales=[np.linalg.norm(a.transData.transform([1,0])-a.transData.transform([0,0])) for a in axes]
    assert abs(scales[0]-scales[1])<1.e-8
    if key in ('F0_shell','F0_polar'):
        global previous
        if key=='F0_shell':previous=scales[0]
        else:assert np.isclose(previous,scales[0])
    # Local isometric sheets in the two cylindrical tangent directions, or exact normal sections.
    for i,ax in enumerate(grid[1]):
        ax.axis('off');ax.set_aspect('equal')
        ax.set_xlim(-1.66,1.66);ax.set_ylim(-.86,.86)
        def title(t):ax.text(.5,1.015,t,transform=ax.transAxes,ha='center',va='bottom',size=9.45,c=NAVY)
        def arrow(v,c,origin=(0,0)):
            ax.add_patch(FancyArrowPatch(origin,np.array(origin)+v,arrowstyle='-|>',mutation_scale=9,color=c,lw=1.38,zorder=7,shrinkA=0,shrinkB=0))
        if key in ('F5','F0_polar'):
            def polar(R,theta):
                r=R*(1.22 if i and key=='F0_polar' else 1.)
                a=theta if i==0 or key=='F0_polar' else 1.16*theta+.85*np.log(R/1.3)
                return np.array([r*np.sin(a),r*np.cos(a)-(1.18 if i and key=="F0_polar" else 1.03)])
            for R in [1.05,1.3,1.55]:
                line=np.array([polar(R,v) for v in np.linspace(-.67,.67,60)])
                ax.plot(*line.T,color=SLATE,lw=.68)
            for theta in np.linspace(-.56,.56,5):
                line=np.array([polar(R,theta) for R in np.linspace(.91,1.61,80)])
                ax.plot(*line.T,color='#B97B19' if theta==0 else SLATE,lw=1.65 if theta==0 else .78)
            zz=polar(1.3,0);ax.scatter(*zz,s=13,c=NAVY,zorder=9)
            arrow((polar(1.3001,0)-zz)*1900,NAVY,zz)
            title(['End view of material ray','End view of '+('spiral' if key=='F5' else 'radial image')][i])
            ax.text(0,-.79,[r'$\Theta=0$',r'$\theta=0.85\log(R/1.3)$' if key=='F5' else r'$r=1.22R$'][i],ha='center',fontsize=9.4,c=NAVY)
        elif key=='F4':
            ratio=(1.3**3+1.25)**(1/3) if i else 1.3
            for j in [-1,1]:
                t=np.linspace(-.47,.47,60); c=np.array([j*.76,-ratio+.22])
                ax.plot(c[0]+ratio*np.sin(t),c[1]+ratio*np.cos(t),color=SLATE,lw=1.3)
                for u in [-.33,0,.33]:
                    v=np.array([np.sin(u),np.cos(u)])
                    arrow(-.27*v,NAVY,c+ratio*v)
                ax.text(c[0],-.34,r'$|\kappa_%d|=1/%s$'%(1 if j==-1 else 2,'r' if i else 'R'),ha='center',fontsize=9)
            title(['Perpendicular normal sections','Two inward normal sections'][i])
            ax.text(0,-.68,[r'$R=1.3$',r'$\Gamma=1/r^2>0$'][i],ha='center',fontsize=9.4,c=NAVY)
        else:
            # Convert the map to orthonormal coordinates on this particular layer.
            d=np.array([0.,0.,1.]) if key!="F0" else np.array([0.,1.,0.]); e=np.cross(d,n)
            L=np.array([e,d])@F@np.array([U,V]).T if i else np.eye(2)
            exact={'F1':[[np.sqrt(2.1),0],[.18,1]],'F2':[[1/1.3,0],[.25/1.3,1]],'F3':[[1,.52*1.3],[0,1]],'F5_zero':[[1.16,0],[0,1/1.16]],'F0':[[1.25,0],[0,.8]],'F0_shell':[[1.22,0],[0,1/1.22**2]]}
            if i: assert np.allclose(L,exact[key],atol=1.e-12,rtol=0), (key,L)
            # F3 has U circumferential and its image along e_theta.
            assert np.allclose((np.array([e,d]).T@L if i else np.array([U,V]).T),np.array([F@U,F@V]).T if i else np.array([U,V]).T)
            def dot(q):return L@np.array(q)
            for k in np.linspace(-.48,.48,5):
                for q in [[(-.68,k),(.68,k)],[(1.42*k,-.48),(1.42*k,.48)]]:
                    ax.plot(*np.array([dot(z) for z in q]).T,c=SLATE,lw=.57)
            for ang,c in zip([.22,1.1],[TEAL,RUST]):
                step=dot([.45*np.cos(ang),.45*np.sin(ang)])
                arrow(step,c);tag(ax,np.zeros(2),step,int(c==RUST))
            ax.scatter(0,0,c=NAVY,s=9,zorder=8)
            # Side ruler at identical intrinsic height. Cross track = one tangential unit.
            txt={'F1':('Plane',r'Developed shell'),'F2':('Developed shell','Plane'),'F3':('Developed shell','Torsion on the sheet'),'F5_zero':('Developed shell','Zero logarithmic shear'),'F0':('Principal plane','Unequal stretches'),'F0_shell':('Developed shell','Stretched shell')}[key][i]
            title(txt)
            ab={'F1':('Y,Z',r'r\theta,z'),'F2':(r'R\Theta,Z','y,z'),'F3':(r'R\Theta,Z',r'r\theta,z'),'F0':('X,Y','x,y')}.get(key,(r'R\Theta,Z',r'r\theta,z'))[i]
            ax.text(0,-.79,'$('+ab+')$',ha='center',fontsize=9.4,c=NAVY)
            # short coordinate ruler showing fixed, common scale
            arrow((.3,0),NAVY,(-1.49,-.24));arrow((0,.3),NAVY,(-1.49,-.24))
            ax.text(-1.32,.15,'0.3',ha='center',fontsize=9.4,c=NAVY)
    polar_view=key in ('F5','F0_polar')
    parts=[('Teal','1',TEAL),('Rust','2',RUST),
           ('Gold','patch / ray' if polar_view else 'tangent patch',GOLD),
           ('Navy','normal / ray tangent' if polar_view else 'inward normals' if key=='F4' else 'face normal',NAVY)]
    from matplotlib.offsetbox import HPacker,TextArea,AnchoredOffsetbox
    items=[]
    for label,meaning,ink in parts:
        items.append(HPacker(children=[TextArea(label,textprops=dict(size=9.6,color=ink,weight='bold')),
             TextArea(meaning,textprops=dict(size=9.6,color=NAVY))],align='baseline',pad=0,sep=3))
    legend=HPacker(children=items,align='baseline',pad=0,sep=15)
    fig.add_artist(AnchoredOffsetbox(loc='lower center',child=legend,pad=0,borderpad=0,
          frameon=False,bbox_to_anchor=(.5,.004),bbox_transform=fig.transFigure))
    from matplotlib.transforms import Bbox
    crop=Bbox.from_extents(.37,-.035,6.08,3.055) if compact else 'tight'
    fig.savefig(PTH/f'atlas_{key}.pdf',bbox_inches=crop,pad_inches=.035,metadata={"CreationDate":None,"ModDate":None});plt.close(fig)
    print(key,'detF',round(np.linalg.det(F),9),'lengths',*[round(np.linalg.norm(v),7) for v in (a1,a2)],'upper scale',round(scales[0],5))
if __name__=='__main__':
    for key,data in D.items():make(key,data)
