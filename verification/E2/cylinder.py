"""Rotational and translational symmetries. Exact angular closure in the tangent case."""
import sympy as S
x,s,k,b,d = S.symbols("x s k b d")
a=2*x/(1+x*x)
h=(1-x*x)/(1+x*x)
U=k*h-s*a
V=k*a+s*h
v=S.factor(V-(V+s*h)/U)
G=1+h*h-U
J=S.factor(-h*v-a+k*a*h-s*a*a)
H=S.factor(-a*v+2*h-k*h*h+s*a*h)
assert S.factor(s*H-k*J)==0

def derivative(f):
    return S.factor(s*S.diff(f,s)+(1+x*x)*v*S.diff(f,x)/2)

def numerator(f):
    return S.fraction(S.factor(f))[0]

row=S.factor(derivative(J)-J-s*G)
F=S.cancel(numerator(row)/s)
assert S.Poly(F,x,s,k).is_primitive and (S.degree(F,x),S.degree(F,s),S.degree(F,k))==(8,4,4)
DF=numerator(derivative(F))
res=[]
for val in (1,2,3):
    assert S.degree(F.subs(s,val),x)==S.degree(F,x) and S.degree(DF.subs(s,val),x)==S.degree(DF,x)
    r=S.resultant(F.subs(s,val),DF.subs(s,val),x)
    res.append(S.Poly(r,k).monic())
gcd=res[0].gcd(res[1]).gcd(res[2])
assert S.factor(gcd.as_expr()-(k-2)*(k+2)**2)==0
for val in (2,-2):
    f=F.subs(k,val)
    if val==2:
        assert S.rem(f,x,x)==0
        f=S.cancel(f/x)
    field=derivative(f).subs(k,val)
    assert S.Poly(S.gcd(f,numerator(field)),s,x).total_degree()==0
print("Angular residual degrees (8,4,4). Exact specialized resultant gcd (k-2)(k+2)^2.")
print("Remaining factors at +2,-2 have no invariant curve; x=0 is constant.")
AA=S.sqrt(1-b*b)
er=(d*b-1-b*b)/AA
p=S.factor(((d-2*b)*S.diff(er,b)-er)*AA**3)
assert S.Poly(p,b).LC()==-3
assert S.expand((1-b*b)**2*(k*b-1)-k*b**3*(1+b*b-k*b)).subs(b,0)==-1
print("Both zero-axial-frequency cases checked including the zero angular character.")

# Trace constants, radial-end discriminant, and the nonzero source of the singular shear.
r=S.symbols('r',positive=True)
A,B,C,D=S.symbols('A B C D')
f=A+B/r**2
g=C*r+D/r
assert S.simplify(S.diff(f,r)+2*f/r-2*A/r)==0
assert S.simplify(S.diff(g,r)+g/r-2*C)==0
disc=S.expand(r**4*(1-4*f*f-4*g*g))
assert S.Poly(disc,r).degree()<=6 and all(i%2==0 for (i,),v in S.Poly(disc,r).terms())
print("Radial trace primitives; discriminant is a cubic in squared radius after clearing r^4.")
