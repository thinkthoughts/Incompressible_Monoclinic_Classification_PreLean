from scaling import proof
import sympy as sp
X=sp.symbols("a b c d e f g h i j k l m n o");a,b,c,d,e,f,g,h,i,j,k,l,m,n,o=X
pck,V=proof()
eq=[q for s in pck for q in s[0]]
z0=2*a*b+8*b**2+8*b*c-d-4*f
weights=[1,1,1,2,2,2,2,2,3,3,3,3,4,4,5]
rd=lambda t:[t[0]+t[4],2*t[5]-t[7]-2*t[2]+t[6],2*t[5]-t[7]+2*t[2]-t[6],t[8],t[17],0,t[10]]
sel={1:[0,3,6],2:[1,2,3,4,6],3:[0,1,3,5],4:[0,1],5:[0]}
D=[sp.expand(rd(V[wt+1])[idx]) for wt in range(1,5) for idx in sel[wt]]
S=[None]+[v[2] for v in pck]
def act(q,D=D):return sum(q.diff(z)*z1 for z,z1 in zip(X,D))
def sub0():
 return {f:(2*a*b+8*b**2+8*b*c-d)/4}
def sub1():
 return {a:1,l:-(8*b**2*d+4*b**2+4*b*d**2+16*b*d-2*b+3*d**2+7*d-26)/4,g:-(4*b*d+2*b+3*d+7)/4,f:(8*b*b+8*b*c+2*b-d)/4}
def c1(pol):
 return sp.factor(pol.subs(sub1()))

r=sp.Symbol("r")
u0=r
# U=lambda Euler at the chosen weighted point. lambda=r
def chart(q0):
    if q0==1:
        su=sub1()
        su[d]=2*b+2
        su[r]=-2*(1+b+c)
        return su, [8*b*b+24*b+13]
    if q0==2:return {a:0,b:1,d:0,g:-r-2-2*c},[]
    if q0==3:return {a:0,b:0,c:1,g:0},[]
    if q0==4:return {a:0,b:0,c:0,g:0,h:0,d:1},[]
    if q0==5:return {a:0,b:0,c:0,g:0,h:0,d:0,e:1},[]
def apply(q,su):
    return sp.expand(q.xreplace(su))
def gbsolve(q0,nmax=4):
    su,eqs=chart(q0)
    su[f]=sub0()[f]
    for it in range(4):su={x:apply(v,su) if hasattr(v,'xreplace') else sp.Integer(v) for x,v in su.items()}
    for n0 in range(2,nmax+1):
        rows=([x for x in pck[n0-1][0]]+[tt-r*(n0-1)*hh for tt,hh in zip(V[n0],S[n0-1])])
        rhs=eqs+[apply(q,su) for q in rows]
        rhs=[t for t in rhs if t!=0]
        zz=[x for x in [o,n,m,i,j,k,l,e,f,g,h,d,c,r,b,a] if x not in su and any(t.has(x) for t in rhs)]
        if not zz: continue
        G=sp.groebner(rhs,*zz,domain=sp.QQ)
        eqs=list(G)

        if eqs==[1]:break
    return su,eqs

r=sp.Symbol('r')
def cases(z):
 w={a:0,b:0,c:0,d:0,e:0,f:0,g:0,h:0,i:0,j:0,k:0,l:0,m:0,n:0,o:o,r:0}
 if z==5:w.update({e:1,k:k,i:-10*k,j:32*k})
 if z==3:w.update({c:1,h:2,e:e})
 if z==2:w.update({b:1,c:c,f:2*(1+c),g:-2*(c+1),h:2*c*(c+1),k:4*(1+c)**2,l:-8*(1+c)**2})
 if z==6:w.update({b:1,c:-sp.S.Half,e:e,f:1,g:-1,h:-sp.S.Half,j:2*e,k:1-e/2,l:-2,n:3*e})
 if z==7:w.update({b:1,c:-1,g:-r,l:-2*r**2,r:r})
 return {x:sp.sympify(y) for x,y in w.items()}

def reduce_all(ideal,req):
    Z=sp.groebner(ideal,o,n,m,i,j,k,l,e,h,g,f,d,c,b,a,r,domain=sp.QQ)
    for z in req:
        assert Z.reduce(sp.expand(z))[1]==0,z
def verify():
    lo=eq[:7]
    reduce_all(lo,[a*a*z0])
    reduce_all(lo+[a,b-1],[d,z0])
    reduce_all(lo+[a,b],[z0**2])
    reduce_all(lo+[z0,a-1],[l-sub1()[l],g-sub1()[g]])
    for v0 in [D[0]+2*a*(a+b+c),D[1]+2*b*(b+c)+g,
               D[2]-(9*a*a+3*a*b-3*a*c+2*b*b+14*b*c+12*c*c+g-6*h)]:
        assert sp.expand(v0.subs(sub0()))==0,v0
    b1=c1(D[1]-b*D[0])
    d1=c1(D[3]-2*d*D[0])
    assert sp.expand(4*b1-(4*b*d+10*b+3*d+7))==0
    assert sp.expand(2*d1-(4*b*d+2*b+7*d-1))==0
    reduce_all([b1,d1],[d-2*b-2,8*b*b+24*b+13])
    print("B reduced relation, three first velocities and the a=1 projective field verified")
    for z in [1,4,3,5,2]:
        su,rels=gbsolve(z,5)
        assert all(sp.sympify(x).xreplace(su)==x for x in su.values())
        R0=rels+[x-y for x,y in su.items()]
        def forced(i0,extra):
            reduce_all(R0+extra,[x-y for x,y in cases(i0).items()])
        if z in (1,4):assert rels==[1]
        if z==3:forced(3,[])
        if z==5:
            reduce_all(R0,[r**3])
            forced(5,[r])
        if z==2:
            reduce_all(R0,[r**5*(c+1)])
            reduce_all(R0+[r],[(2*c+1)*e])
            forced(2,[r,e])
            forced(6,[r,2*c+1])
            forced(7,[c+1])
        print("B chart",z,"basis length",len(rels),"conclusions verified")
if __name__=='__main__':verify()

