"""The zero-spin A contact. Work over QQ through total degree three."""
from states import *
F,R,p=specialize(1,0)
eye=sp.eye(24)
jrow=2*eye[5,:]-eye[7,:]+eye[6,:]-2*eye[2,:]
prow=2*eye[5,:]-eye[7,:]-eye[6,:]+2*eye[2,:]
U=stack(*[eye[i,:] for i in (1,0,8,17,23)],jrow,prow)
C=ker(U)
T=ker(stack(observ(F,R),F[0]**7))
K=T*(U*T).inv()
assert K.cols==7
for H in F:check(H*K-K*U*H*K)
check((U*F[0]*K)**2)
A,*z=ring('b c s y w j p',QQ)
b,c,ss,yy,ww,j,q=z
def low(f,d):return A.from_dict({m:a for m,a in f.items() if sum(m)<=d})
def comb(M,g):return [sum((f*QQ.convert(a) for a,f in zip(row,g) if a),A.zero) for row in M.tolist()]
def der(g,h,k):return [low(sum((f.diff(t)*v for t,v in zip(z,h) if v),A.zero),k) for f in g]
linear=[f+QQ.convert(a) for f,a in zip(comb(K,z),p)]
def compose(g,d,funcs):
    @lru_cache(None)
    def ev(m):
        if not m:return A.one
        return low(ev(m[:-1])*g[m[-1]],d)
    return [[sum((ev(m)*QQ.convert(a) for m,a in f),A.zero) for f in L] for L in funcs]
def equations(g,d):
    r,h0,h1=compose(g,d,[ff]+walk)
    h=[h0,h1]
    f=[comb(U,h0) for h0 in h]
    return f,[r]+[[u-v for u,v in zip(H,der(g,f0,d))] for H,f0 in zip(h,f)]
def project(g):
    # Check the pressure and spin coordinates before restricting the group.
    assert comb(U,[f-QQ.convert(a) for f,a in zip(g,p)])==z
def solve():
    g=linear
    project(g)
    assert not any(sum(equations(g,1)[1],[]))
    B=[(eye-K*U)*d for d in F]
    for k in (2,3):
        h,l=equations(g,k)
        # Use the entire remainder through k. A lower-degree term known
        # modulo m^k must still be retained modulo m^(k+1).
        mat=R
        rhs=l[0][:]
        for d in range(2):
            mat=stack(mat,R*B[d])
            rhs.extend([a+b for a,b in zip(comb(R,l[d+1]),der(l[0],h[d],k))])
        mat=stack(mat,B[0]**(k+1))
        vals=[A.zero for _ in g]
        for a0 in range(k+1):
            vals=[a+b for a,b in zip(comb(B[0]**a0,l[1]),der(vals,h[0],k))]
        rhs.extend(vals)
        X=mat*C
        sel=list(X.T.rref()[1])
        assert len(sel)==C.cols
        W=-C*X[sel,:].inv()
        g=[u+v for u,v in zip(g,comb(W,[rhs[i] for i in sel]))]
        project(g)
        print("Order",k,"pivots",sel)
    return g
def span(g,extra=[]):
    h,r=equations(g,3)
    piv={};pool=[]
    def send(f):
        while f:
            t=min(f,key=lambda m:(sum(m),m))
            if t in piv:
                f-=piv[t]*f[t]
                continue
            f=f.quo_ground(f[t])
            piv[t]=f;pool.append(f);break
    for f in sum(r,[])+extra:send(f)
    for f in pool:
        for v in h:send(der([f],v,3)[0])
        if min(map(sum,f))<3:
            for t in z:send(low(t*f,3))
    return pool
def cut(f):return f.compose(b,A.zero).compose(c,A.zero)
rel=[q**2-j**2-6*ss*j**2,j*q-j**2-3*ss*j**2,
     ww*q-28*ss*j+52*ss*q-ss**2*(104*j+148*q)/3+105*j**3,
     ww*j+52*ss*j-28*ss*q+ss**2*(148*j+104*q)/3-105*j**3,
     yy*q+2*ss*j-6*ss*q+ss**2*(8*j+10*q)/3-15*j**3/2,
     yy*j-6*ss*j+2*ss*q-ss**2*(10*j+8*q)/3+15*j**3/2]
def verify_rows(pool):
    L=[cut(f) for f in pool if cut(f)]
    ms=sorted(set(m for f in L+rel for m in f),key=lambda m:(sum(m),m))
    X=Mat([[sp.Rational(f.get(m,0)) for m in ms] for f in L+rel])
    r=len(X[:-6,:].rref()[1])
    assert len(X.rref()[1])==r
    print("Cubic equation ranks before and after slicing",len(pool),r)
    # A quartic cancellation. Multiplying any remainder by s,j or p
    # puts it in m^5.
    assert j*rel[2]-q*rel[3]-28*ss*rel[0]==105*j**4+105*j**3*q+ss**2*(400*j**2-296*j*q-104*q**2)/3
    assert 52**2-28**2!=0
    print("Six equations and pressure cancellation verified.")
def test_cubic():
    verify_rows(span(solve()))
if __name__=='__main__':test_cubic()
