"""Test three regular quotient obstructions at rational data and a known plane frame.

In material axes the section has the Cartesian unit basis ex,ey,ez below.
Frame coordinates W are exponential rotation coordinates centered at this point.
Only their Taylor polynomial through the tested degree enters the calculation.
"""
import math
import sympy as sp

u, v, n = sp.eye(3).columnspace()
ex = (4*u-3*n)/5
ey = v
ez = (3*u+4*n)/5
T0 = [u*u.T,v*v.T,u*v.T+v*u.T]
H = sp.Matrix([[0,0,-sp.Rational(1,2)],[0,0,sp.Rational(1,2)],[1,-1,0]])
zero = sp.zeros(6,1)
def skew(w):
    a,b,c = w
    return sp.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])

def symbol(covector):
    cols=[]
    for state in sp.eye(6).columnspace():
        om=skew(state[:3,:])
        cols.append(sp.Matrix.vstack(*[(om*T-T*om)*covector-state[3+j]*covector for j,T in enumerate(T0)]))
    return sp.Matrix.hstack(*cols)

def highest(order):
    A = sp.zeros(9*order,6*(order+1))
    for i in range(order):
        A[9*i:9*i+9,6*i:6*i+6]=symbol(ex)
        A[9*i:9*i+9,6*i+6:6*i+12]=symbol(ey)
    return A

def shifted_force(jets, order, concurrent):
    # Construct the lower-order terms with the homogeneous unknowns set to zero.
    fac=math.factorial
    coeff={h:w/(fac(h[0])*fac(h[1])) for h,w in jets.items()}
    def stress(T):
        total={(0,0):T}
        term=total.copy()
        for power in range(1,order+1):
            nxt={}
            for (a,b),w in coeff.items():
                if a+b==0: continue
                O=skew(w[:3,:])
                for (i,j),C in term.items():
                    if a+b+i+j>order: continue
                    key=(a+i,b+j)
                    nxt[key]=nxt.get(key,sp.zeros(3))+(O*C-C*O)/power
            term=nxt
            for key,C in term.items():
                total[key]=total.get(key,sp.zeros(3))+C
        return total
    tensors=[stress(T) for T in T0]
    def effective(j,a,b):
        return tensors[j].get((a,b),sp.zeros(3))-coeff.get((a,b),zero)[j+3]*sp.eye(3)
    rows=[]
    for b in range(order):
        a=order-1-b
        for j in range(3):
            E=(a+1)*effective(j,a+1,b)*ex+(b+1)*effective(j,a,b+1)*ey
            E+=sum((H[j,i]*effective(i,a,b)*ez for i in range(3)),sp.zeros(3,1))
            if concurrent:
                E-=(a+b)*effective(j,a,b)*ez
            rows.append(fac(a)*fac(b)*E)
    return sp.Matrix.vstack(*rows)

def test(concurrent):
    jets={(0,0):zero}
    for order in (1,2,3):
        A=highest(order)
        rhs=-shifted_force(jets,order,concurrent)
        if order==3:
            left=sp.Matrix.hstack(*A.T.nullspace()).T
            assert left.rows==3
            obs=left*rhs
            assert obs!=sp.zeros(3,1)
            return list(obs)
        sol,params=A.gauss_jordan_solve(rhs)
        if order==1:
            assert len(params)==3
            sol=sol.subs(dict(zip(params,[1,2,3])))
        for i in range(order+1):
            jets[order-i,i]=sol[6*i:6*i+6,:]
        if order==1:
            Nx=skew(jets[1,0][:3,:])*n
            Ny=skew(jets[0,1][:3,:])*n
            assert Nx.cross(Ny)!=sp.zeros(3,1)
            spatial=Nx*ex.T+Ny*ey.T
            assert spatial[1,0]-spatial[0,1]!=0 # n dot curl n
    raise AssertionError("missing third-order test")

# Parallel known family: n is constant, doubled phase is (n dot X)/(n dot ez),
# directors turn by its negative half angle, and all three forces are zero.
jets={(0,0):zero}
for key,direction in [((1,0),ex),((0,1),ey)]:
    inc=zero.copy()
    inc[2]=-n.dot(direction)/(2*n.dot(ez))
    jets[key]=inc
for order in (1,2,3):
    # Include the exact first derivatives in the lower terms at order one here.
    assert shifted_force(jets,order,False)==sp.zeros(9*order,1)
print("Arbitrary physical spin frequency in the known plane family, normalized to one: verified through all three orders.")
for concurrent in (False,True):
    print("Concurrent" if concurrent else "Parallel",
          "regular rank-two twisting sample, three compatibility readings:",test(concurrent))
