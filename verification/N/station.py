from states import *
a,z0=sp.symbols("a z")
half=sp.S.Half
u=s+z0/4
v0=2*s**2+s*z0-y
T=Mat([half,-half,a/2,-half,-half,a/2,a,a,s,(z0-6*a*a)/8,-u,a*s/2,-u,u,-a*s/2,
        a*s,-a*s,y,s*(z0-6*a*a)/4,v0,v0,a*(y-s*s),a*(y-s*s),W0])
normal=[rephase(f+w*g,h-1) for h,f,g in zip(ph,n0,V)]
rotation=[rephase(-f,h-1) for h,f in zip(ph,P)]
one=sp.eye(24)
p=2*one[5,:]-one[7,:]+2*one[2,:]-one[6,:]
j=2*one[5,:]-one[7,:]-2*one[2,:]+one[6,:]
trow=one[0,:]+one[4,:]
c=T.subs({a:1,z0:2})
@lru_cache(None)
def initial():
    f=jac(walk[0],c)-2*E
    g=jac(walk[1],c)
    r=jac(ff,c)
    m=jac(normal,c)
    return f,g,r,m
def family():
    A,*raw=ring("a s z y W",QQ)
    point=[A.from_expr(t0) for t0 in T]
    @lru_cache(None)
    def val(m):
        if not m:return A.one
        return val(m[1:])*point[m[0]]
    def ev(rows):
        return Mat([sum((val(m)*QQ.convert(c) for m,c in f),A.zero).as_expr() for f in rows])
    check(ev(ff))
    check(ev(walk[0])-2*a*E*T-(a*a-z0/2)*T.diff(a))
    check(ev(walk[1]))
    U=Mat.hstack(E*T,*[T.diff(v) for v in (a,s,z0,y)])
    n=Mat([(z0+4*s)/2,-a*(z0+2*s)/2,-(z0*s+4*s*s+2*y)/2,-z0*(z0+2*s),W0-y*(z0+4*s)])
    check(ev(normal)-(U*n)[:23,:])
    check(ev(rotation)-(U*Mat([-2,a,2*s,2*z0,4*y]))[:23,:])
    # Scale, a, s, z, y and w are independent.
    assert U[[0,2,8,10,17],:].det().is_nonzero
    c=T.subs({a:1,z0:2,y:s,W0:-2*s})
    check(evaluate(rotation,c)-(U*Mat([-2,a,2*s,2*z0,4*y])).subs({a:1,z0:2,y:s,W0:-2*s})[:23,:])
    check(evaluate(normal,c)+(E*c)[:23,:]+(s+1)*evaluate(rotation,c))
    print("Null family and C0 motion verified")
    return c
