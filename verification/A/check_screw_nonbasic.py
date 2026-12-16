"""Exact screw-Killing normal checks and nonbasic-phase unit-ideal certificate.

This is a necessary-conditions contradiction on the open branch N(phi) != 0.
All polynomial ideal computations use exact rational arithmetic over QQ(t).
The variable t=c**2/r**2 varies on every radial open interval, so a unit ideal
over QQ(t) suffices: clearing rational denominators yields a nonzero polynomial
in t which would have to vanish on an interval.
"""
import sympy as s
import pickle
from pathlib import Path

# Independent direct stress calculation in the cylindrical orthonormal frame.
r,c,theta,z=s.symbols('r c theta z',real=True,positive=True)
radius=s.sqrt(r*r+c*c)
W=s.Function('W')(r,theta,z)
m=s.Matrix([1,s.I*c/radius,-s.I*r/radius])
T=W*m*m.T
div=s.Matrix([
 s.diff(T[0,0],r)+s.diff(T[0,1],theta)/r+s.diff(T[0,2],z)+(T[0,0]-T[1,1])/r,
 s.diff(T[1,0],r)+s.diff(T[1,1],theta)/r+s.diff(T[1,2],z)+2*T[1,0]/r,
 s.diff(T[2,0],r)+s.diff(T[2,1],theta)/r+s.diff(T[2,2],z)+T[2,0]/r])
L=s.diff(W,r)+s.I*c/(r*radius)*s.diff(W,theta)-s.I*r/radius*s.diff(W,z)
A=(r*r+2*c*c)/(r*radius**2)
assert all(s.simplify(v)==0 for v in div-m*(L+A*W))
print('Direct cylindrical stress divergence verified.',flush=True)

# Physical first-order phase system derived in screw_normal_exclusion.tex.
a,k,x,y,h,w=s.symbols('a k x y h w')
variables=[a,k,x,y,h,w]
A=a+2*k; E=(a+3*k)/2; C=(a+4*k)/2; D=-a*(a+4*k)/4
X={a:a*(k-a),k:-k*(k+3*a),x:h-E*x-2*x*y,y:x*x-y*y-C*y-D-w,
   w:-2*w*(k+2*a+y),h:-(3*a+k/2)*h+x*(2*w+(5*k*k+a*k)/4+k*y)}
Y={a:0,k:0,x:x*x-y*y-A*y/2-D+w,y:h+E*x+2*x*y,w:2*w*x,
   h:-k*x*x/2+k*y*y/2+k*A*y/4+k*D/2+w*((3*k+2*a)/2+2*y)}
Z={a:0,k:0,x:-w*(A+2*y),y:2*w*x,w:-w*(2*h+k*x),
   h:w*(2*(x*x+y*y)+(5*k+2*a)*y+3*k*k+s.Rational(9,2)*a*k+a*a+2*w)}
def derivative(f,rules,vs=variables):
 return s.expand(sum(s.diff(f,v)*rules[v] for v in vs))

constraints=[]
for name,U,V,comm in [
 ('XY',X,Y,{v:-k*Y[v]-2*Z[v] for v in variables}),
 ('XZ',X,Z,{v:-3*a*Z[v] for v in variables}),
 ('YZ',Y,Z,{v:0 for v in variables})]:
 for v in [x,y,h,w]:
  f=s.factor(derivative(V[v],U)-derivative(U[v],V)-comm[v])
  if f==0:continue
  # The XZ and YZ obstructions each carry w, which is nonzero on this branch.
  if name!='XY':f=s.cancel(f/w)
  constraints.append(f)

# Normalize by a>0: t=k/a, x<-x/a, y<-y/a, h<-h/a², w<-w/a².
# Eop=X/a; Fop=Y/a; Gop=Z/a². The same symbol names denote normalized jets.
t=s.symbols('t')
subs={a:1,k:t}
weights={x:1,y:1,h:2,w:2}
Eop={t:-2*t*(t+1)};Fop={t:0};Gop={t:0}
for v in [x,y,h,w]:
 Eop[v]=s.expand((X[v]-weights[v]*v*(k-a)).subs(subs))
 Fop[v]=s.expand(Y[v].subs(subs))
 Gop[v]=s.expand(Z[v].subs(subs))
normalized=[s.expand(p.subs(subs)) for p in constraints]
state=[t,x,y,h,w]
def normalized_derivative(f,op):return derivative(f,op,state)

domain=s.QQ.frac_field(t)
basis=s.groebner(normalized,h,w,x,y,domain=domain,order='grevlex')
records={'initial_constraints':normalized,'operators':[Eop,Fop,Gop],
         'stage0':[p.as_expr() for p in basis.polys]}
print('Stage 0: exact Groebner basis has',len(basis.polys),'polynomials.',flush=True)
new=[]
for p in basis.polys:
 for op in [Eop,Fop,Gop]:
  residue=s.factor(basis.reduce(normalized_derivative(p.as_expr(),op))[1])
  if residue!=0:new.append(s.fraction(s.cancel(residue))[0])
records['prolongation_remainders']=new
basis=s.groebner([p.as_expr() for p in basis.polys]+new,h,w,x,y,domain=domain,order='grevlex')
records['stage1']=[p.as_expr() for p in basis.polys]
assert records['stage1']==[s.Integer(1)]
print('Stage 1:',len(new),'nonzero derivative remainders; exact basis = {1}.',flush=True)
out=Path(__file__).with_suffix('.pkl')
out.write_bytes(pickle.dumps(records,protocol=4))
print('Saved exact input/output certificate:',out.name,flush=True)
