"""Independent spatial divergence and director-stress tests."""
import sympy as s
x,y=s.symbols("x y",real=True)
R=s.symbols("R",positive=True)
rad=s.sqrt(x*x+y*y)
rotation=s.Matrix([[x/rad,-y/rad,0],[y/rad,x/rad,0],[0,0,1]])
components=s.symbols("rr tt zz rt rz tz")
slopes=s.symbols("rr1 tt1 zz1 rt1 rz1 tz1")
def sym(v):
    a,b,c,d,e,f=v
    return s.Matrix([[a,d,e],[d,b,f],[e,f,c]])
# Prescribe arbitrary values and radial derivatives at radius R, then
# differentiate the Cartesian matrix. Rotation gives the result on the circle.
tau=rotation*(sym(components)+(rad-R)*sym(slopes))*rotation.T
force=(tau[:,0].diff(x)+tau[:,1].diff(y)).subs({x:R,y:0})
rr,tt,zz,rt,rz,tz=components
rr1,tt1,zz1,rt1,rz1,tz1=slopes
target=s.Matrix([rr1+(rr-tt)/R,rt1+2*rt/R,rz1+rz/R])
assert (force-target).applyfunc(s.simplify)==s.zeros(3,1)
print("Cartesian divergence gives the three cylindrical force components, including the angular factor 2.")
# Check all seven stress generators against the normal/tangent block.
l,h,j,t,q=s.symbols("lambda h j t q",nonzero=True)
B=s.Matrix([[l,0,0],[0,h,j],[0,j,t]])
v=s.Matrix([0,*s.symbols("v1 v2")]);w=s.Matrix([0,*s.symbols("w1 w2")])
dy=lambda a,b:a*b.T
def stresses(B,v,w):
    return [2*B,-2*B.inv(),2*dy(v,v),2*(dy(v,B*v)+dy(B*v,v)),
            2*dy(w,w),2*(dy(w,B*w)+dy(B*w,w)),q*(dy(v,w)+dy(w,v))]
assert all(T[0,1]==T[0,2]==0 for T in stresses(B,v,w))
BH=s.Matrix([[h,j,0],[j,t,0],[0,0,l]])
vh=s.Matrix([v[1],v[2],0]);wh=s.Matrix([w[1],w[2],0])
assert all(T[0,2]==T[1,2]==0 for T in stresses(BH,vh,wh))
assert s.expand(stresses(BH,v,w)[3][0,2]-2*j*v[1]*v[2])==0
print("All seven elastic generators preserve the required block; the mixed radial-axial shear test agrees.")
a,b,c=s.symbols("a b c",nonzero=True)
D=s.Matrix([[1,1,1],[a,b,c],[1/a,1/b,1/c]])
assert s.factor(D.det()-(b-a)*(c-a)*(c-b)/(a*b*c))==0
print("Unit reference length and two directional readings recover the three squared eigencomponents at simple spectrum.")
