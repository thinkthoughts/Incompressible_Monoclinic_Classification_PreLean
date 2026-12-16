"""Exact coordinate models inspired by the supplied Edition 15 review plates 01,03,04,06.
Labels use separate title and equation bands. All projection maps are explicit.
The projected data do not assert an incidence on the actual component."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from plate_fonts import pin
import numpy as np
pin(10,10)
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm','pdf.fonttype':42,'font.size':10})
navy,teal,clay,pale,gray,gold='#203b4a','#006e72','#ac4821','#c4d7da','#6a878e','#996518'
dest=Path(__file__).resolve().parents[1]/'paper/figures'
def open_panels(titles,H=2.62):
    global fig,height
    height=H*72
    fig=plt.figure(figsize=(6.4,H))
    axes=[]
    for i,name in enumerate(titles):
        w=1/len(titles)
        a=fig.add_axes([(i+.035)*w,0,.93*w,1])
        a.set(xlim=(0,100),ylim=(0,100));a.axis('off')
        word(a,50,94,name,navy,9.9,True)
        if i:a.plot([-3.77]*2,[4,97],lw=.65,c=pale,clip_on=False)
        axes.append(a)
    return axes
def word(a,x,y,v,c=navy,sz=10,bold=False):
    a.text(x,y,v,color=c,va='center',ha='center',weight='bold' if bold else 'normal',size=sz)
def plot(a,x,y,c=teal,lw=1.2,ls='-'):
    a.plot(x,y,color=c,lw=lw,linestyle=ls)
def arrow(a,p,q,c=gray):
    a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=8,lw=.9,color=c))
def dot(a,x,y,c=clay):
    a.scatter(x,y,color=c,s=20,edgecolor='white',lw=.45,zorder=9)
def emit(k):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    boxes=[]
    for ax in fig.axes:
        for t in ax.texts:
            b=t.get_window_extent(renderer=renderer)
            assert fig.bbox.contains(*b.min) and fig.bbox.contains(*b.max),(k,t.get_text(),b)
            for n,u in boxes:assert not b.overlaps(u),(k,n,t.get_text())
            boxes.append((t.get_text(),b))
    fig.savefig(dest/(k+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
    print(k)
# Projection of three ambient coordinates along an orbit, with the section at A=1.
a,b=open_panels(['Residual scale on three readings','Two coordinates on the quotient'])
l=np.linspace(.028,1.36,120)
def proj(A,t,B):return 14+43*A+9*t,33+19*t+17*B
for c,h in [(.28,-.55),(.42,.38),(.67,-.28),(.79,.36)]:
    plot(a,*proj(l,c*l*l,h*l**3),teal,1.3)
    dot(a,*proj(1,c,h))
    dot(b,14+83*c,53+40*h)
a.scatter(14,33,s=23,edgecolor=clay,facecolor='white',linewidth=.94,zorder=10)
for p,q in [((-.15,-.72),(1.04,-.72)),((1.04,-.72),(1.04,.59)),((1.04,.59),(-.15,.59)),((-.15,.59),(-.15,-.72))]:
    plot(a,*proj(1,*np.array([p,q]).T),gray,.8,'--')
word(a,60,77,'$A=1$',clay);word(a,20,22,'vertex removed',clay,9.3)
word(a,50,8,r'$(\lambda,\ c\lambda^2,\ h\lambda^3)$',teal,11)
arrow(b,(14,53),(91,53));arrow(b,(14,26),(14,80))
word(b,90,46,'$c$');word(b,8,80,'$h$')
word(b,53,21,'one dot for each projected orbit',clay,9.2)
word(b,50,8,r'$c=t/A^2,\quad h=B/A^3$',teal,11)
emit('cone')
# Oblique views with common axes and scale. Base parameter in [-.72,.72].
axs=open_panels(['The initial surface','Along the curve','At the point'],2.68)
def view(y,u,v):return 50+40*y+32*u,54+7.4*y-22*u+25*v
for i,a in enumerate(axs):
    def f(y,u):
        return view(y,u,(y+y*y)*u+u*u if i==0 else (y+y*y)*u if i==1 else y*u)
    ys=np.linspace(-.72,.72,141);us=np.linspace(-.39,.39,111)
    for u in np.linspace(-.39,.39,11):plot(a,*f(ys,u),gray,.48)
    for y in np.linspace(-.72,.72,13):plot(a,*f(y,us),teal,.77)
    if i<2:plot(a,*f(ys,0),clay,1.95)
    if i==1:plot(a,*f(.36,us),gold,2.3)
    dot(a,*f(0,0),navy)
    word(a,50,21,['$u=v=0$','$y$ retained','weights $1,2,3$'][i],clay)
    word(a,50,8,[r'$v=(y+y^2)u+u^2$',r'$V=(y+y^2)U$',r'$V=YU$'][i],teal,10.5)
emit('two_cones')
# Weighted return slots on one conditional base. Actual parabola and exact comparison.
a,b=open_panels(['One tangent at the common end','Separating the directions'],2.74)
s=np.linspace(0,1,201)
for Y in [-2.15,-2.,-1.85,-1.7,-1.55,-1.4,-1.25,-1.12,-1.,-.8,-.65]:
    w=6*Y+4
    # Affine projection with S8 horizontal. Retain S17 and S23 in the ordinate.
    plot(a,10+78*s,65+8*Y*s**2+1.92*w*s**3,clay if Y in (-2,-1) else teal,1.1)
dot(a,10,65);word(a,10,73,'$B$',clay,11)
arrow(a,(11,68),(48,68),navy);word(a,52,71,'$s$',navy)
word(a,50,19,r'$(S_8,S_{17},S_{23})=(s,Ys^2,ws^3)$',navy,10)
word(a,50,7.5,'base on the conditional line',clay,9.3)
Y=np.linspace(-2.24,.2,190)
plot(b,87+33*Y,70-9*Y**2,teal,1.3)
Y=np.linspace(-2.25,-.41,99)
plot(b,87+33*Y,70+4.5*(6*Y+4),clay,1.3,'--')
for y in [-1,-2]:dot(b,87+33*y,70-9*y*y,navy)
word(b,25,78,'$w=6Y+4$',clay);word(b,72,43,'$w=-2Y^2$',teal)
word(b,51,18,r'$Y=S_{17}/s^2,\qquad w=S_{23}/s^3$',navy,10.5)
word(b,50,7.5,'two possible stops',navy,9.3)
emit('returnfan')
# b and x hereafter denote rescaled coordinates.
def trace(b,eps):return -16*b*b/np.sqrt(1-16*eps**2*b*b)
def axes(a):
    arrow(a,(6,69),(91,69));arrow(a,(50,23),(50,83))
    word(a,94,69,'$b$');word(a,44,82,'$x$')
a,b=open_panels(['The three leading projections','Approach at finite scale'],2.8)
axes(a);axes(b)
z=np.linspace(-.215,.215,181)
plot(a,[50,50],[24,78],teal,1.68)
plot(a,[8,89],[69,69],gold,1.68,'--')
plot(a,50+182*z,69+50*trace(z,0),clay,1.67)
word(a,18,77,r'$\mathcal{T}$',gold,12);word(a,59,81,r'$\mathcal{A}$',teal,12);word(a,66,38,r'$\mathcal{C}$',clay,12)
word(a,50,17,'$x=-16b^2$ on the parabola',clay,10)
word(a,50,6.9,r'$\mathcal{D}\subset\mathcal{T}$ has $h=-2b^2$',navy,10)
for eps,col,ls in [(1,clay,'-'),(.65,gold,':'),(0,teal,'--')]:
    M=np.linspace(-.46,.46,211)
    B=M/(2*(1+eps**2*M*M));X=-4*M**2/(1-eps**4*M**4)
    assert np.allclose(X,trace(B,eps))
    plot(b,50+182*B,69+50*X,col,1.7,ls)
    j=[1,.65,0].index(eps)
    plot(b,[4+31*j,13+31*j],[17,17],col,1.6,ls)
    word(b,23+31*j,17,('$1$','$0.65$','$0$')[j],col,10)
word(b,50,7,r'$\epsilon$ decreases from $1$ to $0$',navy)
emit('leading')
a,b=open_panels(['Three traces through the mark','One ideal of departures'],2.83)
axes(a)
plot(a,[50,50],[23,79],teal,1.65)
plot(a,[8,89],[69,69],gold,1.65,'--')
z=np.linspace(-.192,.192,181)
plot(a,50+182*z,69+46*trace(z,1),clay,1.47)
plot(a,50+182*z,69+46*trace(z,0),navy,1.28,':')
word(a,18,78,'$x=0$',gold);word(a,64,81,'$b=0$',teal)
word(a,50,18,r'$x=\chi(b,1)$   finite scale',clay,10)
word(a,50,7,r'$x=-16b^2$   dotted limit',navy,10)
word(b,50,79,'Seven differences from the graph')
word(b,50,67,r'$h,\ u,\ p,\ L,\ d,\ j,\ r$',teal,11)
word(b,50,54,r'$f_*=b\,x\,(x-\chi)$',clay,12)
plot(b,[8,92],[46,46],gray,.7)
word(b,50,37,r'$\det=32/3$     last coefficient $-3$',navy,10)
word(b,50,24,r'$\operatorname{ord} I=\nu$',teal,11)
word(b,50,10,r'each generating velocity has order $>\nu$',clay,9.5)
emit('interpolate')

