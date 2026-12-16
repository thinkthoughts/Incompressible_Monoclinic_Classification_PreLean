from cone import *
import arcs as base
H=shift(poly())
def tryone(case):
    A,*xs=ring("c e k o r",QQ)
    y=base.cases(case)
    yc=[None]+[[A.from_expr(t.xreplace(y)) for t in col] for col in base.S[1:]]
    gb=[]
    for k in range(6,11):
        rhs=counter(A,yc)(H,k,2)
        L=mtx(k);ix=list(L.T.rref()[1])
        assert len(ix)==26
        ms,B=columns(rhs)
        sol=-L[ix,:].inv()*B[ix,:]
        W=basis(L*sol+B).rref()[0]
        Xs=fromcols(A,ms,sol)
        P0=[t.as_expr() for t in fromcols(A,ms,W)]
        yc.append(Xs)
        gb=list(sp.groebner(gb+P0,*[base.c,base.e,base.k,base.o,base.r],domain=sp.QQ))
        if case==5:
            if k==6:assert gb==[base.k**2]
            if k==10:assert base.o**2 in gb
        elif gb==[base.o]:break
    if case!=5:assert gb==[base.o]
    print("B family",case,"higher horizontal equations through",k,"kill the remaining coefficients")
A0,d0,r0=sp.symbols("A d R")
pars=[A0,d0,s,r0]
def model(A,d,s,r):
    u=A/2-(A-d)*s;v=A/2+(A-d)*s
    q=-(u-v)/2-(v-d)*s
    y=-2*r*s
    b=-2*s*s-y+4*r*s
    aa=(-u*u-2*u*u*s+u*d+2*u*d*s+v*v-2*v*v*s-v*d+2*v*d*s-4*d*d*s-2*s*s+2*r*s)/2
    return Mat([half,-half,u,-half,-half,v,d,d,s,(2*u*v-A*d-d*d-s+r)/2,-r,q,-r,r,(u-v)*s-q,d*s,-d*s,y,
              aa,b,b,d*(y-s*s),d*(y-s*s),4*s**3-12*r*s*s])
def tangency():
    A,d,s,r=pars
    M=model(*pars)
    B,*xs=ring("A d s R",QQ)
    vals=[B.from_expr(sp.expand(q)) for q in M]
    @lru_cache(None)
    def mon(m):
        if not m:return B.one
        return mon(m[1:])*vals[m[0]]
    def ev(rows):
        return Mat([sum((mon(m)*QQ.convert(n) for m,n in row),B.zero).as_expr() for row in rows])
    check(ev(ff))
    ZZ=ev(Z)
    speeds=[[2*(d*d+s-r),2*(A*d+s-r),2*s*(2*d-A),2*(-A*s+d*r+d*s)],
          [0,0,4*s*s*(d-A),4*s*s*(d-A)],[-A*(r-s),-d*(r-s),2*r*s,-2*(r*r-3*r*s+s*s)]]
    for H0,speed in zip([*walk,normal],speeds):
        vec=ev(H0)
        check(vec+vec[0]*ZZ[:len(vec),:]-(M.jacobian(pars)*Mat(speed))[:len(vec),:])
    check(2*E*M+ZZ-M.jacobian(pars)*Mat([A,d,2*s,2*r]))
    print("Comparison family on c=1 verified including both horizontal w rows and 23 normal rows")
def match(z):
    su=base.cases(z)
    su[base.o]=sp.Integer(0)
    if z==5:su[base.k]=sp.Integer(0)
    su={k:t.xreplace(su) for k,t in su.items()}
    x=sp.Symbol('x')
    def trunc(q):
        return sp.Poly(q,x).rem(sp.Poly(x**6,x)).as_expr().expand()
    X0=S+sum((Mat([q.xreplace(su) for q in col[:24]])*x**i for i,col in enumerate(base.S[1:],1)),sp.zeros(24,1))
    X0=X0.applyfunc(trunc)
    aa,dd,ss,rr=X0[2]+X0[5],X0[6],X0[8],-X0[10]
    if z in (2,7):
        zz=4*(rr-ss)
        Y=T.subs({a:aa,z0:zz,s:ss,y:X0[17],W0:X0[23]})
        assert ss.coeff(x,1)==1 and zz.coeff(x,1)==(-4*(base.c+1) if z==2 else 0)
    else:
        Y=model(aa,dd,ss,rr)
        print("family",z,"A-d",sp.factor((aa-dd).coeff(x,2)),"R-s",sp.factor((rr-ss).coeff(x,1)))
        if z in (3,5):assert ss==0
    assert not any((X0-Y).applyfunc(trunc))
def verify():
    family()
    tangency()
    for q0 in [5,3,2,6,7]:
        tryone(q0)
        match(q0)
if __name__=='__main__':verify()

