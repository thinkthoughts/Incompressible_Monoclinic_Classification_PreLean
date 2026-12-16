"""D_0. Run the contact checks first, then the four-dimensional zero-weight calculation."""
import sympy as sp
from sympy import Matrix as Mat
from contact import center_input,one,stack,J,jac,QQ,D,xs,mv,counter,dr,columns,fromcols,chk,E,weights
M,U,s0,A,R,H,G,T,Z,ff,tab=center_input
P=[1,3,6,9]
FF=Mat.hstack(U,-M)
AA=stack(A,jac(G),jac(T),R,J,one[P,:]).row_join(sp.diag(FF,FF,FF[:23,:],sp.zeros(22,0)))
ix=list(AA.T.rref()[1])
assert AA.shape==(93,42) and len(ix)==42
L=AA[ix,:].inv()*sp.eye(AA.rows)[ix,:]
chk(L*AA-sp.eye(42))
# The first 24 rows of tab are H-Z plus the unknown orbit corrections.
aa=[h[:] for h in tab[:24]+G+T+ff]+[[] for _ in range(6)]
for j0 in range(1,3):
    for i0 in range(24-(j0==2)):
        aa[24*j0+i0].extend([((24+6*j0,i0),QQ(weights[i0])),((24+6*j0,),QQ.convert(weights[i0]*s0[i0]))])
        for mon,cc in Z[i0]:
            aa[24*j0+i0].append(((25+6*j0,)+mon,cc))

def loop(end):
    y=[None]
    res=[D.zero]*AA.rows
    def known():
        h0=counter(D,y)(aa,k,2)
        for i0 in range(3):
            for k0 in range(2,k):
                for j0 in range(24-(i0==2)):
                    h0[i0*24+j0]-=dr(y[k+1-k0][26+6*i0:30+6*i0],y[k0][j0])
        return h0
    def linear_action(p):
        z=[D.zero]*AA.rows
        if k>=2:
            for i0 in range(3):
                for j0 in range(24-(i0==2)):
                    z[i0*24+j0]=dr(y[1][26+6*i0:30+6*i0],p[j0])
        return z
    for k in range(1,end+1):
        rhs=known()
        if k==1:rhs[-4:]=[-x for x in xs[:4]]
        cur=mv(-L,rhs)
        p=cur[:]
        for _ in range(k+1):
            cur=mv(L,linear_action(cur))
            if not any(cur):break
            p=[a0+b0 for a0,b0 in zip(p,cur)]
        assert not any(cur)
        diff=[a0+b0-c0 for a0,b0,c0 in zip(mv(AA,p),rhs,linear_action(p))]
        if k==1:
            assert not any(diff)
            assert p[:24]==mv(M,xs[:4])
        # Retain complete residuals. We do not impose homogeneous parts separately.
        res=[a0+b0 for a0,b0 in zip(res,diff)]
        y.append(p)
    return y,res

def trunc(p,n):
    return D.from_dict({m:z for m,z in p.items() if sum(m)<=n})
def tangent(res):
    mons=[D.one,*xs[:4]]+[xs[i]*xs[j] for i in range(4) for j in range(i,4)]
    rows=[trunc(m*t,4) for m in mons for t in res if t]
    ms,B=columns(rows)
    assert min(map(sum,ms))==2
    ids=sorted(range(len(ms)),key=lambda t:(sum(ms[t]),ms[t]))
    ms=[ms[i] for i in ids]
    mat,piv=B[:,ids].rref()
    assert [sum(sum(ms[i])==j for i in piv) for j in range(2,5)]==[1,6,22]
    pp=fromcols(D,ms,mat[:len(piv),:])
    init=[trunc(q,sum(ms[j])).as_expr() for j,q in zip(piv,pp)]
    a,b,c,d=sp.symbols('a b c d')
    gb=sp.groebner(init,a,b,c,d,domain=sp.QQ,order='grevlex')
    for p in [(a+b+4*d)**2,13*b**4+1792*d**4,d**5]:
        assert not gb.reduce(p)[1]
    print("The 29 initial forms confine the zero-weight tangent cone to the c-axis.")
def velocities(y):
    a,b,c,d,z=sp.symbols('a b c d z')
    def val(i,k):
        return [sp.expand(w.as_expr().subs(d,(z-a-b)/4)) for w in y[k][26+6*i:30+6*i]]
    assert val(0,1)==[2*z,0,-z,-z/2]
    assert val(1,1)==[0]*4
    assert val(2,1)==[0,0,-z,0]
    assert [w.coeff(c,2) for w in val(0,2)[:3]]==[12,0,0]
    assert [w.coeff(c,2) for w in val(2,2)[:3]]==[0,0,-6]
    assert [w.coeff(c) for w in val(2,2)[:2]]==[2*a,2*b]
    print("All linear and quadratic velocity coefficients used in the comparison checked.")
def comparison():
    x,y=sp.symbols('x y')
    m=s0.copy()
    m[6]=m[7]=x
    m[9]=(1-2*x-2*x**2+2*y)/4
    m[10]=m[12]=-y
    m[13]=y
    def value(f):
        return Mat([sum(sp.Rational(c)*sp.prod((m[i]-s0[i]) for i in mm) for mm,c in row) for row in f]).applyfunc(sp.expand)
    chk(value(ff))
    orb=Mat.hstack(E*m,value(Z))
    for f in [H,G,T]:
        v=value(f)
        pr=(v-orb[:len(f),:]*(J*orb).inv()*v[[0,2],:]).applyfunc(sp.factor)
        if f is H:chk(pr-m.diff(x)*2*(x-y-x*(x*x-y))-m.diff(y)*2*y*(x-2*x*x+2*y))
        else:chk(pr)
    print("The comparison plane and all projected speeds agree with the shifted frame polynomials.")
y,res=loop(4)
tangent(res)
velocities(y)
comparison()
