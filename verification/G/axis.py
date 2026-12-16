"""Common null-line exclusion. Real skew and inclination parameters may vanish."""
from frame import *
a,c,w,z=sp.symbols("a c w z")
d=sp.Matrix([1,0,z])
# axis at one mark, signs absorbed into w
G=a*sp.eye(3)+c*d*d.T+w*skew(d)
def flat(M):return sp.Matrix(list(M))
def vec(y):return flat(c*(y*d.T+d*y.T)+w*skew(y))
T=sp.Matrix.hstack(*[flat(G.diff(t)) for t in (a,c,w)],vec(v),vec(n))
M=L*sp.diag(T,T,T)
b=rhs.subs(dict(zip(x,list(G)))).applyfunc(sp.expand)

D=1+z*z
P=-5*a*a*c*c-28*a*c*w*w-2*a*c**3*D+3*w**4+w*w*c*c*D+c**4*D*D
g=sp.Matrix([[P.diff(v0) for v0 in [a,c,w]]+[0,P.diff(z)]])
Mn=M.subs(c,1)
B=sp.polys.matrices.DomainMatrix.from_Matrix(Mn.T).to_field().nullspace().to_Matrix()
assert B.shape==(3,18)
for f in B:
    assert sp.denom(sp.cancel(f))==1
assert (B*Mn).applyfunc(sp.expand)==sp.zeros(3,15)
p0=P.subs(c,1)
assert sp.expand((B[2,:]*b.subs(c,1))[0]-80*w*z**3*(w*w+D)*p0)==0
discr=sp.discriminant(p0,a)
assert sp.expand(discr-844*w**4-132*D*w*w-24*D*D)==0
assert sp.gcd(discr.subs(z,0),discr.subs(z,0).diff(w),domain=sp.QQ)==1
# Independent check of nonzero augmented minors on w=0 and z=0.
spec0={c:1,z:0,w:0,a:0}
assert M.row_join(b).subs(spec0).rank()==16
spec={c:1,w:1,z:1}
Tfull=M.col_join(sp.diag(g,g,g))
rhsall=b.col_join(sp.zeros(3,1))
p1=P.subs(spec)
test=Tfull.subs(spec)
assert test.rank()==15
residuals=[sp.rem(sp.expand(r.dot(rhsall.subs(spec))),p1,a) for r in test.T.nullspace()]
check=(1001-3938*a)/25
assert check in residuals and sp.gcd(check,p1)==1
# At constant first-system rank, the same test can be read from one determinant.
piv=list(M.subs(spec).T.rref()[1])
sub=Tfull.row_join(rhsall)[piv+[18],:].subs(spec)
det=sp.rem(sub.det(method="domain-ge"),p1,a)
assert sp.gcd(det,p1,domain=sp.QQ)==1
print("The polynomial left row, exceptional minor, discriminant and differentiated minor pass.")
print("Rows of the 16-square determinant",piv+[18],"remainder",det)
# Identify the valid quadratic support invariantly.
v0=sp.Matrix([1,0,sp.I])
Y0=sp.Matrix(3,3,sp.symbols("y:9"))
nulltests=sp.Matrix([v0.dot(Y0*v0),v.dot(Y0*v0),v0.dot(Y0*v)])
qtest=list(Y0)
a0=qtest[2]+qtest[6]+sp.I*(qtest[8]-qtest[0])
b0=qtest[3]+sp.I*qtest[5]
f0=qtest[7]-sp.I*qtest[1]
assert (nulltests-sp.Matrix([sp.I*a0,b0,sp.I*f0])).applyfunc(sp.expand)==sp.zeros(3,1)
print("Both common-null-line conditions agree exactly with the transverse four-plane.")
