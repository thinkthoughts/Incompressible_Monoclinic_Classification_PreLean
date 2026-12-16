"""Native vector sections. All maps to the page are explicit below.
A pair of axes denotes a coordinate section. Unscaled incidence drawings have no ticks."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
from plate_fonts import pin
pin(6,6)
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch
from matplotlib import rcParams
out=Path(__file__).resolve().parents[1]/'paper'/'figures'
rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','pdf.fonttype':42,'font.size':9,'axes.unicode_minus':False})
ink='#203b4a'; sea='#126d71'; red='#a44d2b'; gold='#b37922'; grey='#78949b'; pale='#e8f2f1'; muted='#c6d6dc'
N=np.array; seq=np.linspace
def begin(*titles,height=2.26):
    global fig
    fig,axs=plt.subplots(1,len(titles),figsize=(6.4,height))
    fig.subplots_adjust(left=.014,right=.986,bottom=.035,top=1-.32/height,wspace=.12)
    axs=np.atleast_1d(axs)
    for i,(a,title) in enumerate(zip(axs,titles)):
        a.set(xlim=(0,10),ylim=(0,6));a.axis('off')
        a.text(0,1.043,(chr(97+i)+'   ' if len(titles)>1 else '')+title,transform=a.transAxes,va='bottom',color=ink,weight='bold',size=9.6)
        if i: a.plot([-.06,-.06],[.03,1.13],lw=.65,c=muted,transform=a.transAxes,clip_on=False)
    return axs
def write(k):
    fig.canvas.draw()
    for ax in fig.axes:
        for label_ in ax.texts:
            rect=label_.get_window_extent()
            assert fig.bbox.contains(*rect.min) and fig.bbox.contains(*rect.max),(k,label_.get_text(),rect)
    for a in fig.axes:
        for t in a.texts:
            x,y=t.get_position()
            assert np.isfinite(x+y)
    fig.savefig(out/(k+'.pdf'),metadata={'CreationDate':None})
    plt.close(fig);print(k,flush=True)
def label(a,x,y,s,col=ink,sz=9,ha='center'):
    a.text(x,y,s,ha=ha,va='center',color=col,size=sz,zorder=13)
def line(a,x,y,c=sea,lw=1.35,ls='-'):
    a.plot(x,y,color=c,lw=lw,ls=ls,solid_capstyle='round')
def path(a,pts,c=sea,lw=1.35,ls='-'):
    line(a,*N(pts).T,c,lw,ls)
def arrow(a,p,q,c=ink,w=1.12,curve=0):
    a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=9,color=c,lw=w,zorder=8,connectionstyle=f'arc3,rad={curve}',shrinkA=0,shrinkB=0))
def mark(a,x,y,c=red):
    a.scatter(x,y,s=19,c=c,ec='white',lw=.55,zorder=9)
def patch(a,pts,c=pale,edge=grey):
    a.add_patch(Polygon(N(pts),closed=True,facecolor=c,edgecolor=edge,lw=.72))
def axes(a,x,y,u,v,lx,ly):
    arrow(a,(.5,y),(u,y),grey,.73);arrow(a,(x,.89),(x,v),grey,.73)
    label(a,u+.33,y,lx);label(a,x,v+.30,ly)
# Elevations and exact tangential graph slopes at a grid of sample points.
a,b=begin('Normals to leaves','A twisting plane field')
def proj(x,y,z):return N([5+2.7*x+1.15*y,2.73+.83*y+.26*x+1.38*z])
for z in [-.87,0,.87]:
    f=lambda x,y:proj(x,y,z+.19*x*x)
    xx=seq(-1,1,40)
    for y in [-.8,0,.8]:path(a,[f(x,y) for x in xx],sea if z==0 else grey,.94)
    for x in [-1,-.5,0,.5,1]:
        path(a,[f(x,-.8),f(x,.8)],grey,.65)
        p=f(x,0);arrow(a,p,p+proj(-.19*x,0,.5)-proj(0,0,0),red,.95)
for y in [1,0,-1]:
    for x in [-1,0,1]:
        o=proj(x,y,0)
        patch(b,[proj(x+i,y+j,x*j) for i,j in [(-.29,-.35),(.29,-.35),(.29,.35),(-.29,.35)]])
        arrow(b,o,o+proj(0,-x*.61,.61)-proj(0,0,0),red)
        mark(b,*o,sea)
label(a,5,5.42,r'$z=s+0.19x^2$');label(b,5,5.42,r'$\mathrm{d}z=x\,\mathrm{d}y$')
label(a,5,.22,'one label on each sheet',sea);label(b,5,.22,'one tangent patch at each dot',sea)
write('planegrid')
a,b=begin('A helix on each cylinder','Transverse half-plane')
for p in [a,b]:
    s=seq(0,4*np.pi,260)
    x=5+2.54*np.cos(s);y=1.0+.288*s+.55*np.sin(s)
    for i in [0,1,2]:
        t=seq(0,np.pi*2,100);line(p,5+2.54*np.cos(t),1.0+.288*2*np.pi*i+.55*np.sin(t),muted,.8)
    path(p,[(5,.47),(5,5.18)],grey,.74,'--')
    if p is b:
        patch(p,[(5,.65),(8.6,.65),(8.6,5.11),(5,5.11)])
    line(p,x,y,sea,1.7)
    for j in [0,1,2]:
        t=2*np.pi*j;mark(p,7.54,1.0+.288*t)
        if p is b:label(p,8.1,1.25+.288*t,str(j),red)
    for t in [2,8.4]:
        arrow(p,(5+2.54*np.cos(t),1.0+.288*t+.55*np.sin(t)),(5+2.54*np.cos(t+.36),1.0+.288*(t+.36)+.55*np.sin(t+.36)),sea,1.45)
label(a,5,5.64,r'$(r\cos t,r\sin t,z_0+ct)$');label(b,5,5.64,r'$\theta=0\ \mathrm{mod}\ 2\pi$')
label(a,5,.18,r'$r$ and pitch fixed along an orbit');label(b,5,.18,r'$\Delta z=2\pi c$',red)
write('helix')
a,b=begin('Section at $A=1$','Projected orbits')
u=seq(0,1.3,100)
for s in [.18,.52,1.,1.23]:
    line(a,1.25+5.7*u,.91+1.92*s*u*u,sea if s==1 else grey,1.58 if s==1 else .83)
axes(a,1.25,.91,9.05,5.25,'$A$','$t$')
path(a,[(6.95,.92),(6.95,5.2)],red,1.04,'--');mark(a,6.95,2.83)
label(a,7.12,5.61,'$A=1$',red);label(a,5.2,.33,'$t/A^2$ fixed on each path')
for j in range(4):
    t=.18+.48*j;h=1.05+1.19*j
    line(b,1.12+3.5*u,.81+1.46*t*u*u,sea if j==2 else grey,1)
    arrow(b,(5.88,.82+2.44*t),(7.89,h),grey,.76)
    mark(b,8.17,h,sea if j==2 else red)
label(b,3,5.38,r'$(A,t)\mapsto (\lambda A,\lambda^2t)$')
label(b,8.1,5.38,'$t/A^2$');label(b,5,.28,'a two-coordinate projection')
write('weights')
# Translation and lateral field on a possible pole divisor
a,b=begin('Rescaled normal motion','Horizontal speed at $Z_0=2$')
for j in range(3):
    y=1.5+1.24*j
    path(a,[(1.2,y),(8.86,y)],grey,.86)
    for x in [1.4,3.8,6.2]:arrow(a,(x,y),(x+1.5,y),sea,1.5)
label(a,5,5.18,'$V_*q_8=1$');label(a,5,.50,'a complete affine spin line',sea)
u=seq(-1.37,1.37,85)
axes(b,5,3,9,5.27,'$a$',r'$\dot a$')
line(b,5+2.3*u,3+1.37*(u*u-1),sea)
for x in [2.7,7.3]:mark(b,x,3)
for x,v in [(1,.98),(4.7,-1.13),(6.54,-1.15),(7.85,.96)]:arrow(b,(x,3),(x+v,3),red)
label(b,2.27,2.54,'$-1$');label(b,7.73,2.54,'$1$')
label(b,5,.43,r'$\dot a=a^2-1$')
label(b,2.35,5.63,'Double root',ink,9);label(b,2.35,5.02,r'only at $Z_0=0$',ink,9)
write('poleflow')
a,b=begin('The two ratio equations','Three exact positions',height=2.47)
def field(t,y):
    x,r=y;return N([2*(x-1)*(r-x-1),2*r*(1-2*x+2*r)])
def xy(x,y):return N([3.96+2.48*x,.97+1.62*y])
axes(a,3.96,.97,9.03,5.38,r'$\alpha$',r'$R$')
for p,q,co,st in [((1,0),(1,2.57),sea,'-'),((-1,0),(1.57,2.57),sea,'-'),((-1.16,0),(1.94,0),red,'--'),((.5,0),(1.95,1.45),red,'--')]:
    path(a,[xy(*p),xy(*q)],co,1.07,st)
for start in [(-.85,.34),(.4,.27),(1.38,.36),(1.52,1.66),(.57,1.05)]:
    ts=seq(0,.49,300)
    def leave(t,v):
        x,r=v
        return min(x+1.24,1.92-x,2.57-r,r)
    leave.terminal=True
    sol=solve_ivp(field,[0,.49],start,rtol=2e-11,atol=5e-13,t_eval=ts,events=leave)
    assert sol.success
    X,Y=sol.y; m=(X> -1.24)&(X<1.92)&(Y<2.57)&(Y>0)
    coords=xy(X[m],Y[m]).T
    path(a,coords,ink,1);mark(a,*coords[0],ink)
    k=len(coords)-1
    if k>3:arrow(a,coords[k-3],coords[k],ink,.91)
path(a,[xy(.29,.216),xy(1.6,.74)],gold,1.8,':')
label(a,2.00,4.89,r'slope $2/5$',gold)
arrow(a,xy(.42,.268),xy(.87,.448),gold,1.32)
label(a,7.36,5.28,r'$\alpha=1$',sea)
mark(a,*xy(1,.5));label(a,8.68,1.65,r'$(1,\frac{1}{2})$',red)
label(a,2.44,.33,r'$\dot\alpha=0$   solid',sea);label(a,7.18,.33,r'$\dot R=0$   dashed',red)
label(b,5,5.19,'$c=a=1,\\quad r=0$')
arrow(b,(.48,3.21),(9,3.21),grey);label(b,9.4,3.21,'$d$')
for i,name in enumerate([r'$D_{-2}$','$D_0$','$B$']):
    x=1.4+3.33*i;mark(b,x,3.21);label(b,x,3.84,name,ink,11);label(b,x,2.60,'$%d$'%(i-1))
label(b,5,1.22,r'$d=1$  with the return data',sea);label(b,5,.58,'forces both isolated contacts',sea)
assert np.linalg.norm(field(0,[1,.5]))==0
write('ratios')
a,b=begin('Recorded stationary values','Order on one branch')
axes(a,6.6,4.25,9.12,5.34,'$y$','$w$')
u=seq(-2.36,1,120)
line(a,6.6+2.27*u,4.25-.30*2*u*u,sea,1.75)
u=seq(-2.54,-.16,66)
line(a,6.6+2.27*u,4.25+.30*(6*u+4),red,1.24,'--')
for u in [-2,-1,0]:mark(a,6.6+2.27*u,4.25-.60*u*u)
label(a,2.98,3.61,'$(-1,-2)$');label(a,3.44,1.29,'$(-2,-8)$');label(a,7.78,3.57,'$(0,0)$')
label(a,2.63,4.97,'$w=-2y^2$',sea);label(a,6.02,.48,'$w=6y+4$  conditional',red)
# real section of ramification model
u=seq(-1,1,90)
line(b,5+3.48*u,1.45+2.8*u*u,sea,1.63)
path(b,[(.87,1.45),(9.07,1.45)],grey,.81)
for j in [-1,1]:
    mark(b,5+2.46*j,2.85);path(b,[(5+2.46*j,2.85),(5,1.45)],grey,.8,'--')
mark(b,5,1.45);label(b,5,5.1,r'$y-Y=u^2$   (model)')
label(b,5,3.49,r'$Mu\sim b u$');label(b,5,.58,r'$M(y-Y)\sim 2 b(y-Y)$')
write('record')

a,b=begin('Take order along a curve','Cut the positive cone')
u=seq(-1,1,100)
line(a,5+3.86*u,2.2+.8*u+.59*u*u,sea,2)
for x in [-.91,-.56,-.21,.14,.49,.84]:
    p=N([5+3.86*x,2.2+.8*x+.59*x*x]); v=N([-.63*(.8+1.18*x),1.79])
    arrow(a,p,p+v,red);mark(a,*p,sea)
label(a,5,5.55,r'along the curve    $n_{\rm sl}\leq4$');label(a,5,.92,r'$y$ varies at order zero',sea)
label(a,5,.31,r'first transverse classes in $\mathfrak{a}/\mathfrak{a}^2$')
patch(b,[(5,1.1),(1.24,4.22),(8.76,4.22)])
u=seq(-np.pi,np.pi,100)
line(b,5+3.76*np.cos(u),4.22+.68*np.sin(u),grey)
for x in [2.28,4.1,6.8,7.66]:
    line(b,[5,x],[1.1,4.22+.68*np.sqrt(1-((x-5)/3.76)**2)],sea,.8)
path(b,[(1.91,3.83),(5,1.1),(6.2,4.86)],red,1.75,'--');mark(b,5,1.1)
label(b,5,5.55,r'$P=0$ in the cone    $n_{\rm sl}\leq3$');label(b,2.25,2.07,'$P=0$',red)
label(b,5,.42,r'each divisor component   $\dim\leq 2$')
write('pressurecut')
a,b=begin('The section $P=1$','One logarithmic rate')
u=seq(0,2*np.pi,160)
line(a,5+3.71*np.cos(u),3.04+1.55*np.sin(u),grey)
mark(a,5,4.59);arrow(a,(5,4.59),(7.36,4.59),sea,1.8);arrow(a,(5,4.59),(3.58,4.59),red,1.5)
label(a,7.38,5.14,'$X$',sea);label(a,3.21,5.14,'$W_*$',red)
label(a,5,3.02,'$W_*=rX$',ink,12)
label(a,5,.57,'one tangent direction generically')
u=seq(.32,1.58,90)
for k,c,l in zip([1.35,.9,.55,.28],[red,sea,ink,gold],['-','--','-.',':']):
    line(b,.3+4.74*u,.8+1.15*k*u*u,c,1.66,l)
    label(b,8.47,.8+1.15*k*1.58**2,'$%g$'%k,c,8)
label(b,3,5.22,'$s=\\xi^2$',ink,10);label(b,4.28,.39,r'$f/s$ constant   (model)')
write('proportional')
a,b=begin('Velocity along a line','At $z=0$')
axes(a,5,1.15,9.08,5.25,'$b$','$z$')
u=seq(-1.63,1.63,120)
line(a,5+2.45*u,1.15+1.46*u*u,sea)
for z in [0,1]:
    y=1.15+1.46*z
    path(a,[(.89,y),(8.96,y)],red,1,'--')
    for k in ([-1.61,-.42,1.1] if z else [-1.48,.81]):
        arrow(a,(5+k*2.45,y),(5+k*2.45+1.14*np.sign(k*k-z),y),red,1.55)
    for x in ([-1,1] if z else [0]):mark(a,5+2.45*x,y)
label(a,2,5.4,'$z=b^2$',sea);label(a,4.05,3.11,'$z=1$',red);label(a,5,.37,'$z=0$',red)
patch(b,[(.6,2.05),(6.04,.92),(9.41,2.07),(3.93,3.23)])
for i in [-1,0,1]:
    x=4.94+2.07*i;y=2.12-.35*i
    path(b,[(x,y-1.14),(x,y+2.04)],sea,1.17);arrow(b,(x,y+.47),(x,y+1.77),sea)
    mark(b,x,y)
label(b,5,5.45,'full $b$-lines at fixed $(y,w)$')
label(b,1.13,2.64,'$y$');label(b,8.92,2.67,'$w$');label(b,5.55,4.48,'$b$');label(b,5,.41,'$b=0$   stationary plane',red)
write('riclines')
a,=begin('Places on a complete normalized curve',height=2.45)
u=seq(0,2*np.pi,360)
line(a,5+4.3*np.cos(u),4.32+.98*np.sin(u),sea,1.4)
label(a,5,4.45,r'$\widetilde C$     full lift',sea,10)
path(a,[(.7,1.43),(9.3,1.43)],grey,1.12);label(a,9.57,1.43,r'$\mathbf{P}^1_b$')
for x0,co,cap,foot in [(2.6,sea,r'$b_0$  finite',r'$W_x,W_u,W_p$ integral'),(7.4,red,r'$\infty$',r'all places   $\mu\leq-4$')]:
    for x in [x0-.87,x0+.87]:
        y=4.32-.98*np.sqrt(1-((x-5)/4.3)**2)
        mark(a,x,y,co);arrow(a,(x,y-.12),(x0,1.50),co,1)
    mark(a,x0,1.43,co);label(a,x0,.84,cap,co,10);label(a,x0,.21,foot,ink,9)
label(a,5,2.40,r'$b:\widetilde C\longrightarrow\mathbf{P}^1$',ink,10)
write('infty')
# Distinct pressure patterns on the auxiliary grid.
a,b=begin('Grid labels and normal step','Unwinding the radial grid')
for j in range(2):
    y=1.28+2.59*j
    patch(a,[(.85,y),(7.93,y),(9.14,y+1.05),(2.07,y+1.05)])
    for i in range(5):path(a,[(1.4+.65*j+i*1.38,y),(2.61+.65*j+i*1.38,y+1.05)],grey,.65)
arrow(a,(4.76,1.81),(4.76,4.39),red,1.34);arrow(a,(4.76,1.81),(5.41,4.39),sea,1.24)
arrow(a,(5.41,4.39),(4.76,4.39),ink)
label(a,3.36,3.07,'$L\\,n$',red);label(a,6.44,3.07,r'$\partial_t x$',sea)
label(a,5,.48,r'$L n-\partial_t x=x_* b$')
for side in [0,1]:
    for t in seq(-1.14,1.14,7):
        v=t/(1+side)
        path(b,[(2.11+5.1*side,2.91),(2.11+5.1*side+1.82*np.cos(v),2.91+1.82*np.sin(v))],sea,.97)
    for r in [.6,1.1,1.82]:
        v=seq(-1.14,1.14,70)/(1+side)
        line(b,2.11+5.1*side+r*np.cos(v),2.91+r*np.sin(v),grey,.87)
arrow(b,(4.23,2.91),(6.49,2.91),red)
label(b,5,5.38,r'$\zeta_*=\sqrt{h-h_0}$');label(b,2.2,.53,r'angle $\varphi$');label(b,7.35,.53,r'angle $\varphi/2$')
write('unwind')

