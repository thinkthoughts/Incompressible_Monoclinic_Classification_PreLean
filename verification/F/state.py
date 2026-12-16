"""Rational reconstruction. Compute the constant pivots and the only variable pivot.
Only coefficients of the top readings are needed, so lower order terms are not expanded.
"""
from equations import sp, x, X, q, L, rhs, W, basis
from itertools import combinations
pairs=list(combinations(range(3),2))
br={(i,j):X[i,:].T.cross(basis[j])-X[j,:].T.cross(basis[i]) for i,j in pairs}
def section(C, keep):
    cols=[i for i in range(C.cols) if i not in keep]
    A=C[:,cols]
    piv=list(A.T.rref()[1])
    assert len(piv)==len(cols)==C.rank()
    B=sp.zeros(C.cols,C.rows)
    B=sp.eye(C.cols)[:,cols]*A[piv,:].inv()*sp.eye(C.rows)[piv,:]
    return B
def delta(F):
    # F_i maps the current free variables to the derivative of the preceding readings.
    C=sp.zeros(3*F[0].rows,3*F[0].cols)
    for k,(i,j) in enumerate(pairs):
        d,h=F[0].shape
        C[k*d:(k+1)*d,i*h:(i+1)*h]=F[j]
        C[k*d:(k+1)*d,j*h:(j+1)*h]=-F[i]
    return C
def blocks(M):
    d=M.rows//3
    return [M[i*d:(i+1)*d,:] for i in range(3)]
# D x = A(x)+W(q). Lower A is specified by zero free coordinates.
pick1=[14]+list(range(19,27))
A=blocks(section(L,pick1)*rhs)
B=[W[i,:].jacobian(q) for i in range(3)]
assert sp.Matrix.vstack(*B)[pick1,:]==sp.eye(9)
C=delta(B)
pick2=[18,21,22,24,25,26]
assert C.rank()==21
solve2=section(C,pick2)
R=blocks((sp.eye(27)-solve2*C)[:,pick2])
assert sp.Matrix.vstack(*R)[:,5]==sp.eye(27)[:,-1]
# D q = F(x,q)+R*r, F_q computed before taking another commutator.
J=[a.jacobian(x) for a in A]
Fxq=sp.Matrix.vstack(*[sum((br[i,j][l]*B[l] for l in range(3)),sp.zeros(9))
                       -J[j]*B[i]+J[i]*B[j] for i,j in pairs])
Fq=blocks(solve2*Fxq)
D=delta(R)
assert D.rank()==17
assert D.nullspace()==[sp.eye(18)[:,-1]]
solve3=section(D,[17])
# Residual = (1 - D*solve3) * (e_i(e_j q) - e_j(e_i q) - sum c e q).
rcoef=sp.Matrix.vstack(*[Fq[j]*R[i]-Fq[i]*R[j]
                         -sum((br[i,j][l]*R[l] for l in range(3)),sp.zeros(9,6))
                         for i,j in pairs])
debt=((sp.eye(27)-D*solve3)*rcoef).applyfunc(sp.expand)
nonempty=[i for i in range(27) if debt[i,5]!=0]
print("Reconstruction pivots",L.rank(),C.rank(),D.rank())
print("Nonzero residual coefficients of r5",[(i,debt[i,5]) for i in nonempty])
assert debt[nonempty[0],5]==-x[0]-x[4]
# The section at the next step carries no free variable into the first five columns.
assert all(i==17 or D.nullspace()[0][i]==0 for i in range(18))
# The two pure complex shears have constant readings and satisfy the original system.
for sign in (-1,1):
    l=sp.Matrix([1,sign*sp.I,0])
    assert rhs.xreplace(dict(zip(x,list(l*l.T)))).applyfunc(sp.expand)==sp.zeros(18,1)
print("Both constant complex shear contacts verified.")
