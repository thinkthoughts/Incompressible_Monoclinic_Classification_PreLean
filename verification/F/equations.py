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
if __name__ == "__main__":
    assert [list(F) for F in forces] == [
        [x[5]-x[7],x[2],-x[1]],[-x[5],x[6]-x[2],x[3]],
        [x[6]-2*x[2],2*x[5]-x[7],x[0]-x[4]]]
    assert L.rank()==18 and L*sp.Matrix(list(W))==sp.zeros(18,1)
    assert sp.Matrix(list(W)).jacobian(q).rank()==9
    # Full material-basis infinitesimal equivariance, including the derivative index.
    change = sp.Matrix.vstack(*[phase(Y[i,:].reshape(3,3)).reshape(1,9)
                                for i in range(3)]) - H*Y
    sym = sp.Matrix(rows).jacobian(x)*sp.Matrix(list(phase(X)))+L*sp.Matrix(list(change))
    right = list(L.rref()[1])
    B = L[:,right].inv()
    pick = sp.zeros(27,18)
    for j,i in enumerate(right): pick[i,j]=1
    full = pick*B*rhs + sp.Matrix(list(W))
    assert all(sp.expand(p)==0 for p in sym.xreplace(dict(zip(list(Y),full))))
    # Rank when the twist column of the difference vanishes.
    # A real direction a*u+b*v can be tested without denominators.
    r,s = sp.symbols('r s',real=True)
    red = W.subs({c:0,f:0,g:0,h:0})
    V = (r*red[0,:]+s*red[1,:])[:,[2,5,6,7]].jacobian((a,b,d,e))
    assert sp.factor(V.det())==-(r*r+s*s)**2/4
    print("Dyad forces, 18 independent rows, 9 symbol parameters, phase action and horizontal determinant verified.")
