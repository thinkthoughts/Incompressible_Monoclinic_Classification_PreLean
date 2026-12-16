from pole import *
I=sp.I
a,s,Z,y=sp.symbols("a s Z y")
F=sp.Matrix([1,-I,I*a,-I,-1,a,2*I*a,2*a,2*s])/2
qp=[I*(-6*a**2+Z)/8,-(Z+4*s)/4,a*s/2,-(Z+4*s)/4,I*(Z+4*s)/4,-I*a*s/2,a*s,-I*a*s,I*y,s*(Z-6*a**2)/4,I*(Z*s+2*s**2-y),Z*s+2*s**2-y,I*a*(-s**2+y),a*(-s**2+y)]
S=sp.Matrix(list(F)+qp)
def evals(L):
 seen={}
 def get(m):
    if m not in seen:seen[m]=sp.expand(sp.prod(S[j]**i for j,i in enumerate(m) if i))
    return seen[m]
 return sp.Matrix([sp.expand(sum(sp.Rational(c)*get(m) for m,c in f.items())) for f in L])
Es=sp.diag(*([1]*9+[2]*9+[3]*5))
T=sp.Matrix.hstack(Es*S,*[S.diff(z) for z in [a,s,Z,y]])
assert evals(V)*I==S.diff(y)
p=T*sp.Matrix([a,(2*a*a-Z)/4,0,0,0])
n=T*sp.Matrix([-I*(Z+4*s)/2,I*a*(Z+2*s)/2,I*(Z*s+4*s**2+2*y)/2,I*Z*(Z+2*s),I*y*(Z+4*s)])
for w,expected in [(h0,p),(h1,-I*p),(n0,n)]:
    assert all(sp.expand(z)==0 for z in evals(w)-expected)
assert not any(evals(P0))
print("Full triangular family checked for horizontal, regular normal and translation tangency.")
