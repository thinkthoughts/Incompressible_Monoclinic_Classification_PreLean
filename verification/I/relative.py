"""Small chart decompositions and the two relative ranks."""
from mult import *
from functools import reduce
red={U:0,W:0,Y:12*a*a*d+12*b**2-Z*d}
ts=[sp.expand(f.xreplace(red)) for f in generators]
G=sp.groebner([r.subs(d,0) for r in ts],a,b,Z,e,domain=sp.QQ)
assert G.reduce(b**3)[1]==0
G=sp.groebner([r.subs(d,-1) for r in ts],a,b,Z,e,domain=sp.QQ)
assert G.reduce(b*(e**2-16)**2*(e**2-3*e+7)*(e**2+3*e+7))[1]==0
ps={d:-1,b:-a,e:4,Z:8*a*a-14,Y:8*a*a-14,U:0,W:0}
assert sp.expand(rels[7].xreplace(ps)+144*(a*a-1))==0
fs=generators+[D(f,F) for f in generators for F in [hp,hm]]
for i,(p,fix) in enumerate([({e:4,d:-1,Z:-6,Y:-6,a:1,b:-1,U:0,W:0},[b,e,U,W,Z,Y]),
                           ({e:2,d:-1,Z:-4,Y:-4,a:0,b:0,U:0,W:0},[a,b,e,U,W,Z,Y])]):
 assert all(sp.expand(f.xreplace(p))==0 for f in fs)
 M=sp.Matrix(fs).jacobian(fix).subs(p)
 if i:
    minors=[M[k,:].det(method="domain-ge") for k in [[0,1,2,3,4,5,6],[0,1,4,5,6,14,15]]]
    print("First type, two maximal minors",list(map(sp.factor,minors)))
    assert not sp.gcd(*minors).has(s)
    continue
 minors=[M[k,:].det(method="domain-ge") for k in [list(range(6)),[0,1,2,3,4,6]]]
 print("Second type, two maximal minors",list(map(sp.factor,minors)))
 assert not sp.gcd(*minors).has(s)
 H={a:1,b:-1,e:2,Z:4,Y:4}
 def dd(f):return sp.expand(sum(sp.diff(f,r)*z for r,z in H.items()))
 assert all(sp.expand(dd(f).subs(p))==0 for f in fs)
 aug=M.row_join(sp.Matrix([dd(dd(f)).subs(p)/2 for f in fs]))
 m1=aug[:7,:].det(method='domain-ge')
 m2=aug[[0,1,2,3,4,5,7],:].det(method='domain-ge')
 print("Augmented minors",sp.factor(m1),sp.factor(m2))
 assert not sp.gcd(m1,m2).has(s)
# Low-order relative test over the remaining triangular locus
p={b:0,d:0,e:0,U:0,W:0,Y:0}
F=[b,d,e,U,W,Y]
J=sp.Matrix(generators).jacobian(F).xreplace(p)
P=sp.Matrix(hp).jacobian(F)[[v.index(i) for i in F],:].xreplace(p)
def step(L):
    return (L*P+(a*a-Z/2)*L.diff(a)).applyfunc(sp.expand)
def seq(L):
    return L.col_join(step(L)).col_join(step(step(L)))
j1=seq(J[0:1,:]);j2=seq(J[4:5,:])
assert j2[:,[0,2,3]]==sp.zeros(3)
assert sp.expand(j1[:,[0,2,3]].det()-108*Z**3*(-23*Z+32*s)*(-Z+2*a**2))==0
assert sp.expand(j2[:,[1,4,5]].det()+384*Z*(-52*Z**2+69*Z*a**2+18*a**4))==0
print("Both relative tests on the triangular locus verified.")

