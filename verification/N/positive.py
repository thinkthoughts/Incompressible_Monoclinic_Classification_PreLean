from cone import *
def sub2(rows,q):
    A,*ss=ring('a1 u1',QQ)
    raw=[A.from_expr(z) for z in S]
    vx=[A.from_expr(z) for z in q]
    @lru_cache(None)
    def ev(m,i):
        if not m:return A.one if not i else A.zero
        c=raw[m[0]]*ev(m[1:],i)
        if i:c+=vx[m[0]]*ev(m[1:],i-1)
        return c
    return Mat([sum((ev(m,2)*QQ.convert(z) for m,z in rr),A.zero).as_expr() for rr in rows])
d={y:-2,W0:-8}
S=Y.subs(d)
r,f,g,m=[q.subs(d) for q in [R,F,G,M]]
U=Mat.hstack(E*S,evaluate(Z,S))
fix=[0,8]
pr=U[fix,:].inv()*one[fix,:]
pi=(one-Y.diff(y)*one[17,:])*(one-U*pr)
ev=[1,3,4,9,10,12,13,18,19,20]
od=[2,5,6,7,11,14,15,16,21,22]
assert set(ev+od)==set(range(24))-set([0,8,17,23])
A=close(r[:,:23],[f[:23,:23],g[:23,:23],m[:,:23]])
D=-pi[:,:23]*m
Z0=jac(Z,S)
W=ker(stack(A[:,od],D[od,od]-sp.eye(10)))
z,b=sp.symbols('a1 u1')
C=one[:,od]*W*(stack(one[2,:],p)*one[:,od]*W).inv()
v=C*Mat([z,b])

def verify():
    check((j-2*p)*C)
    check((D[od,od]-sp.eye(10))*C[od,:])
    check(stack(f,g,r)*Y.diff(y))
    check(p*F-2*trow)
    k=pr*f*v
    q2=pi*(sub2(walk[0],v)-k[0]*E*v-k[1]*Z0*v)
    check(p*q2+Mat([6*z*b+b*b]))
    X=Mat(3,3,[sp.I**h*x for h,x in zip(ph[:9],S+v)])
    C0=Mat([[1,1,0],[sp.I,-sp.I,0],[0,0,sp.I]])
    def bracket(i,j):
        a,b=C0[:,i],C0[:,j]
        return C0.inv()*((X.T*a).cross(b)-(X.T*b).cross(a))
    for h0,i0,c0,r0 in [(f,0,Mat([-1,1]),-b),(g,1,Mat([0,1]),-2*b)]:
        br=bracket(i0,2)
        check(br[:2,:]-c0)
        check(Mat([-br[2]+(pr*h0*v)[0]-r0]))
    print("Positive endpoint brackets and twist term in H p checked")
if __name__=='__main__':verify()
