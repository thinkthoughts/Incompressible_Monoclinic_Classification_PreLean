"""Cross-check nine nonrigid drawings against their physical maps in Cartesian axes.
Use the illustrated constants, including origins and offsets. Unit steps in the
orthonormal cylindrical frame already include the radius factor. No files written.
"""
import numpy as np
import itertools
import draw_atlas as art
if not __debug__: raise SystemExit('Enable Python assertions.')
I=np.eye(3)
def rot(t):
    c,s=np.cos(t),np.sin(t)
    return np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
def target(key,X):
    x,y,z=X
    R=np.hypot(x,y)
    phi=np.arctan2(y,x)
    if key.startswith('F0'):
        F=np.diag([1.25,.8,1] if key=='F0' else [1.22,1.22,1/1.22**2])
        return F@X,F
    if key=='F1':
        r=np.sqrt(2*x+2.1); A=rot(y+.15)
        return A@[r,0,z+.18*y],A@[[1/r,0,0],[0,r,0],[0,.18,1]]
    if key=='F2':
        return [R**2/2,phi,z+.25*phi],np.array([[R,0,0],[0,1/R,0],[0,.25/R,1]])@rot(phi).T
    if key=='F3':
        A=rot(phi+.52*z)
        return A@[R,0,z], A@[[1,0,0],[0,1,.52*R],[0,0,1]]@rot(phi).T
    if key=='F4':
        p=np.linalg.norm(X); u=X/p; r=np.cbrt(p**3+1.25)
        return r*u,(r/p)*I+((p/r)**2-r/p)*np.outer(u,u)
    assert key in ('F5','F5_zero')
    K=.85 if key=='F5' else 0.
    A=rot(1.16*phi+K*np.log(R/1.3))
    return A@[R,0,z/1.16],A@[[1,0,0],[K,1.16,0],[0,0,1/1.16]]@rot(phi).T
def unit(v):return v/np.linalg.norm(v)
def check(x,y):
    assert np.max(np.abs(np.asarray(x)-np.asarray(y)))<3.e-12,(key,x,y)
for key,(f,g,T,U,V,mark,*_) in art.D.items():
    for point in [*itertools.product(*[np.linspace(*interval,3) for interval in (T,U,V)]),mark]:
        p=np.array(point,dtype=float)
        y,F=target(key,f(*p))
        A=art.jac(f,p); B=art.jac(g,p)
        check(g(*p),y);check(B@np.linalg.inv(A),F);check(np.linalg.det(F),1.)
        e,h=map(unit,A[:,1:].T);check(e@h,0.)
        normal=unit(np.linalg.solve(F.T,np.cross(e,h)))
        check(normal,unit(np.cross(B[:,1],B[:,2])))
        lengths=[]
        for t in [.22,1.10]:
            v=e*np.cos(t)+h*np.sin(t)
            check(np.linalg.norm(v),1.)
            a=F@v;check(a@normal,0.)
            check(B@np.linalg.solve(A,v),a)
            lengths.append(np.linalg.norm(a))
    print('%-10s  |FN1| = %.8f   |FN2| = %.8f' %(key,*lengths))
print('Nine maps, 27 grid points plus the ring per map. Position, physical gradient, determinant, two tangent images and oriented unit normal agree within 3e-12.')
print('Values above at the ring, before projection. This numerical check concerns the illustrations only.')

# Re-evaluate the drawing programs in a temporary tree, keeping all release assets intact.
from pathlib import Path
from tempfile import TemporaryDirectory
import runpy, shutil
here=Path(__file__).resolve().parent
with TemporaryDirectory() as temp:
    scratch=Path(temp)
    (scratch/'paper/figures').mkdir(parents=True)
    (scratch/'scripts').mkdir()
    for script in ('placement_grid','rigid_atlas','render_case_figures'):
        copy=scratch/'scripts'/(script+'.py')
        shutil.copyfile(here/copy.name,copy)
        env=runpy.run_path(str(copy))
    assert (scratch/'paper/figures/placements.tex').read_bytes()==(here.parent/'paper/figures/placements.tex').read_bytes()
grid=env['grid']
points=np.array(list(itertools.product(np.linspace(0,1,5),repeat=3)))
for i in range(6):
    X=grid(i,0,points,0);x=grid(i,1,points,0)
    A,B,Z=X.T
    R=np.hypot(A,B)
    angle=np.arctan2(B,A)
    if i==0: y=X@np.diag([1.35,1.,1/1.35])
    if i==1: y=np.column_stack((np.sqrt(2*A)*np.cos(B),np.sqrt(2*A)*np.sin(B),Z))
    if i==2: y=np.column_stack((R**2/2,angle,Z))
    if i in (3,5):
        r=np.sqrt(R**2+.5) if i==3 else R
        t=angle+(.65*Z if i==3 else .96*np.log(R))
        y=np.column_stack((r*np.cos(t),r*np.sin(t),Z))
    if i==4:
        radius=np.linalg.norm(X,axis=1)
        y=X*(np.cbrt(radius**3+.6)/radius)[:,None]
    check(x,y)
    def jac(side):
        return np.stack([(grid(i,side,points+h,0)-grid(i,side,points-h,0))/2e-5 for h in I*1.e-5],axis=2)
    assert np.max(abs(np.linalg.det(jac(1))/np.linalg.det(jac(0))-1))<1.e-8
print('Figure 15. Six pairs of maps checked at 125 nodes per map against the caption constants. Volume ratios agree to 1e-8.')
print('Regenerated Figures 4 and 27 with their cofactor, proper rotation, length, obliquity and cross product assertions.')

# Exact sample data behind the circle illustration in Figure 14.
import sympy as sp
a=sp.Matrix([1,0]); b=sp.Matrix([sp.sqrt(2),1])
S=2*(a*a.T-b*b.T); W=sp.eye(2)+a*a.T
for sign in (-1,1):
    g=sp.Matrix([1,-sign])
    assert sp.Matrix.hstack(g,S*g).det().expand()==0
    for orientation in (-1,1):
        z=orientation*sp.Matrix([1,2*sign])/sp.sqrt(5)
        assert z.dot(z)==1 and g.dot(W*z)==0 and z.dot(g)!=0
        z=sp.Matrix([sign*3,orientation*4])/5
        assert z.dot(z)==1 and z.dot(a)**2==sp.Rational(9,25)
print('Figure 14. Four possible tips per example. The two directions in the first circle are not the stress eigenlines.')
