import sympy as s
from functools import lru_cache
from sympy import Matrix as Mat
stack=Mat.vstack
join=Mat.hstack
Z=s.zeros
eye=s.eye
def mat(H,idx):
    return Mat([[sum(c for m,c in h if m==(i,)) for i in idx] for h in H])
def cross(H,idx,v):
    return Mat([sum(c*v[m[0]] for m,c in h if len(m)==2 and m[1]==idx and m[0]<len(v)) for h in H])
a,p=s.symbols('a p')
w=2*a+p/2
v=Mat([a,a+p,w,w,a,-a-p,w,-w,-3*w,-3*w])
first=v.jacobian([a,p])
ap=stack(eye(10)[0,:],Mat([[2,2,-1,-1]+[0]*6]))
assert ap*first==eye(2)
q=s.Symbol('q')
def piv(A):return list(A.rref()[1])
def rk(A):return len(piv(A))
def ker(A):
    z=A.nullspace()
    return join(*z) if z else Z(A.cols,0)
def rep(C,V):
    i=piv(V.T)
    L=V[i,:].inv()*(C*V)[i,:]
    assert C*V==V*L
    return L
def closure(B,A):
    while True:
        C=stack(B,B*A)
        i=piv(C.T)
        if len(i)==B.rows:return B
        B=C[i,:]
def init(rows):
    global H,G,D,R,det,O,E,F,B,Fo,Fe,Hy,Hw,Ro,Re,Ry,Rw
    H,G,D,R,det=rows
    O=range(10);E=range(10,20)
    F=mat(D,range(22))
    Fo=F[:10,:10];Fe=F[10:20,10:20]
    Ro=mat(R,O);Re=mat(R,E)
    assert Fo*first==first and not any(Ro*first)
    def first2(X,i):return join(*[cross(X,i,b) for b in first.columnspace()])
    Hy,Hw=map(lambda i:first2(D[:10],i),[20,21])
    Ry,Rw=map(lambda i:first2(R,i),[20,21])
    assert not any(mat(R,[20,21]))
    assert not any(F[:20,20:])
    assert F[20,20:]==Mat([[8,-1]])
    B=stack((q*eye(10)-Fo).row_join(-Hy-(9-q)*Hw),Ro.row_join(Ry+(9-q)*Rw))
    return B
