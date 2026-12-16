from sub import *
def pa(f):return sp.factor(f.as_expr()) if f else 0
def sh(f):
 x,y=ev(f);assert not(x and y)
 return x+y
r2=solve(hder(dha(forms)),list(range(9,14)))
r3=hder(dha(dha(forms)))
def echelon(L):
 mon=sorted(set.union(*(set(f) for f in L)),key=lambda i:(-sum(i[6:]),-sum(i),i))
 B=sp.Matrix([[sp.Rational(r.get(i,0)) for i in mon] for r in L])
 B,piv=B.rref()
 return [A.from_dict({i:QQ.convert(v) for i,v in zip(mon,B.row(n)) if v}) for n in range(len(piv))]
