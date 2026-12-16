"""Euclidean frame equations from the three dyads, over the rationals."""
import sympy as sp
from itertools import combinations

x = sp.symbols('x:9')
X = sp.Matrix(3, 3, x)
basis = sp.eye(3).columnspace()
u,v,n = basis
H = sp.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
def skew(w):
    a,b,c = w
    return sp.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
def phase(A):
    return A*H - H*A
def div(A,T):
    return sum(((skew(A[i,:])*T - T*skew(A[i,:]))*b
                for i,b in enumerate(basis)),sp.zeros(3,1))
tensors = (u*u.T, v*v.T, u*v.T + v*u.T)
forces = [div(X,T) for T in tensors]
Y = sp.Matrix(3,9,sp.symbols('y:27'))
rows = []
for i,j in combinations(range(3),2):
    bracket = X[i,:].T.cross(basis[j])-X[j,:].T.cross(basis[i])
    rows.extend(Y[i,3*j:3*j+3].T-Y[j,3*i:3*i+3].T
                +X[i,:].T.cross(X[j,:].T) - X.T*bracket)
    for f in forces:
        df = Y*f.jacobian(x).T
        rows.append(df[i,j]-df[j,i]-f.dot(bracket))
L, rhs = sp.linear_eq_to_matrix(rows,list(Y))
q = sp.symbols('q:9')
a,b,c,d,e,f,g,h,k = q
W = sp.Matrix([
 [-3*c+g, -f+h, a-e, -f, -c, (b+d)/4, -e, b, c],
 [-f, -c, (b+d)/4, -c+g, -3*f+h, a, d, e, f],
 [-e, b, c, d, e, f, g, h, k]])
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
D=delta(R)
solve3=section(D,[17])
assert (L.rank(),C.rank(),D.rank())==(18,21,17)
assert D.nullspace()==[sp.eye(18)[:,-1]]
