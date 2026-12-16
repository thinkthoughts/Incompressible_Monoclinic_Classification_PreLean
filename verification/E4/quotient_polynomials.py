from scipy.sparse import coo_matrix
"""Physical Cartesian stress residuals for an axially invariant stress, over a prime field.

The row and column selections for the differential equations are computed
over QQ. Every operation using a prime field is a reduction of the resulting
rational polynomial formula. Labels x,y are the two coordinates in a unit
transverse section. The letter d below counts Taylor degree.
"""
import itertools
import math
from functools import lru_cache

import numpy as np
import sympy as sp

u, v, n = sp.eye(3).columnspace()
ex, ey, ez = (4*u-3*n)/5, v, (3*u+4*n)/5
tensors = (u*u.T, v*v.T, u*v.T+v*u.T)
def reduce_matrix(matrix, prime):
    def residue(x):
        return int(sp.numer(x))*pow(int(sp.denom(x)), -1, prime) % prime
    return np.asarray(matrix.applyfunc(residue).tolist(), dtype=np.int64)

def skew(w):
    a,b,c = w
    return sp.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])

def symbol(covector):
    columns = []
    for state in sp.eye(6).columnspace():
        rotation = skew(state[:3,:])
        columns.append(sp.Matrix.vstack(*[
            (rotation*T-T*rotation-state[3+i]*sp.eye(3))*covector
            for i,T in enumerate(tensors)]))
    return sp.Matrix.hstack(*columns)

@lru_cache(None)
def differential_matrix(order):
    A = sp.zeros(9*order, 6*(order+1))
    for i in range(order):
        A[9*i:9*i+9,6*i:6*i+6] = symbol(ex)
        A[9*i:9*i+9,6*i+6:6*i+12] = symbol(ey)
    if order==1:
        chosen = list(A.rref()[1])
        return A, chosen, A[:,chosen].inv()
    chosen = list(A.T.rref()[1])
    return A, chosen, A[chosen,:].inv()

def monomials(n,d):
    if n==1:
        yield (d,)
        return
    for i in range(d+1):
        for tail in monomials(n-1,d-i):
            yield (i,)+tail

def simplex(n,d):
    return [a for j in range(d+1) for a in monomials(n,j)]

def rotation_coefficients(jets, prime):
    coefficients = {}
    for (a,b), values in jets.items():
        x,y,z = values[:3]
        O = np.zeros((len(x),3,3),dtype=np.int64)
        O[:,0,1], O[:,0,2], O[:,1,2] = -z,y,-x
        scale = pow(math.factorial(a)*math.factorial(b), -1, prime)
        coefficients[a,b] = ((O-O.transpose(0,2,1))*scale) % prime
    return coefficients

def exponential_stresses(O, bases, order, prime):
    # exp(ad_O) T for each Cartesian material tensor.
    for base in bases:
        term={(0,0):base}
        total=term.copy()
        for h in range(1,order+1):
            following={}
            for (i,j),omega in O.items():
                for (k,l),value in term.items():
                    if i+j+k+l<=order:
                        key=i+k,j+l
                        following[key]=following.get(key,0)+(omega@value-value@omega)%prime
            term={key:(arr*pow(h,-1,prime))%prime for key,arr in following.items()}
            for key,arr in term.items():
                total[key]=(total.get(key,0)+arr)%prime
        yield total

def cayley_stresses(O,bases,order,prime):
    # Independent coordinates and recurrence: (I-O/2)R=I+O/2; rotate each
    # physical director and form its dyad. No commutator expansion is used.
    half=pow(2,-1,prime)
    rot={(0,0):np.eye(3,dtype=np.int64)[None,:,:]}
    for degree in range(1,order+1):
        for a,b in monomials(2,degree):
            val=O.get((a,b),0)
            for (i,j),om in O.items():
                if (a-i,b-j) in rot and (a,b)!=(i,j):
                    val=val+(om@rot[a-i,b-j])*half%prime
            if isinstance(val,np.ndarray):
                rot[a,b]=val%prime
    directors=[(0,0),(1,1),(0,1)]
    for first,second in directors:
        series={}
        for (i,j),matrix in rot.items():
            x=matrix[:,:,first,None]
            for (k,l),other in rot.items():
                if i+j+k+l>order:
                    continue
                key=i+k,j+l
                product=x*other[:,None,:,second]
                if first!=second:
                    product=product+matrix[:,:,second,None]*other[:,None,:,first]
                series[key]=(series.get(key,0)+product)%prime
        yield series

def interpolate(points,samples,order,observations,prime):
    # Invert the simplex Newton evaluation matrix, then expand binomial
    # products in ordinary monomials. The final homogeneous variable was 1.
    n=samples.shape[0]
    grid=simplex(n-1,order)
    indices={a:i for i,a in enumerate(grid)}
    loc_i=[]; loc_j=[]; differences=[]; expansions=[]
    for i,alpha in enumerate(grid):
        falling=[]
        for a in alpha:
            coeff=[1]
            for j in range(a):
                coeff=np.convolve(coeff,[-j,1]).tolist()
            falling.append(coeff)
        denominator=math.prod(math.factorial(a) for a in alpha)
        for beta in itertools.product(*[range(a+1) for a in alpha]):
            loc_i.append(i); loc_j.append(indices[beta])
            differences.append((-1)**(sum(alpha)-sum(beta))*math.prod(
                math.comb(a,b) for a,b in zip(alpha,beta))%prime)
            expansions.append(math.prod(f[b] for f,b in zip(falling,beta))*
                              pow(denominator,-1,prime)%prime)
    shape=(len(grid),len(grid))
    def sparse(values):
        return coo_matrix((values,(loc_i,loc_j)),shape=shape,dtype=np.int64).tocsr()
    newton=sparse(differences)@observations[:,:len(grid)].T%prime
    coeffs=(sparse(expansions).T@newton).T%prime
    selected=[0,len(points)//2,len(points)-1]
    evaluation=np.array([np.prod(samples[:-1,selected].T**a,axis=1)%prime for a in grid])
    assert np.array_equal(coeffs@evaluation%prime,observations[:,selected])
    return [(order,{(*a,order-sum(a)):int(c) for a,c in zip(grid,row) if c}) for row in coeffs]

def generate(order_max,prime,chart):
    nvars=3
    points=simplex(nvars-1,order_max)
    samples=np.array([(*pt,1) for pt in points],dtype=np.int64).T
    fx,fy=(reduce_matrix(vec,prime)[:,0] for vec in (ex,ey))
    bases=[reduce_matrix(b,prime)[None,:,:] for b in tensors]
    expansion={'exponential':exponential_stresses,'cayley':cayley_stresses}[chart]
    jets={}; polynomials=[]
    for r in range(1,order_max+1):
        rhs=np.zeros((r,3,3,len(points)),dtype=np.int64)
        O=rotation_coefficients(jets,prime)
        for j,stress in enumerate(expansion(O,bases,r,prime)):
            for i in range(r):
                a,b=r-1-i,i
                fac=math.factorial(a)*math.factorial(b)
                for key,factor,covector in [((a+1,b),a+1,fx),((a,b+1),b+1,fy)]:
                    if key in stress:
                        rhs[i,j]-=fac*factor*(stress[key]@covector).T
        A,chosen,inverse=differential_matrix(r)
        rhs=rhs.reshape(9*r,len(points))%prime
        if r==1:
            free=[j for j in range(12) if j not in chosen]
            sol=np.zeros((12,len(points)),dtype=np.int64)
            sol[free]=samples
            sol[chosen]=reduce_matrix(inverse,prime)@(rhs-reduce_matrix(A[:,free],prime)@sol[free])%prime
        else:
            sol=reduce_matrix(inverse,prime)@rhs[chosen]%prime
            extra=[i for i in range(9*r) if i not in chosen]
            if extra:
                values=(rhs[extra]-reduce_matrix(A[extra,:],prime)@sol)%prime
                polynomials.extend(interpolate(points,samples,r,values,prime))
        for i in range(r+1):
            jets[r-i,i]=sol[6*i:6*i+6]
    return polynomials

def degree_matrix(polynomials,nvars,degree):
    columns={a:i for i,a in enumerate(monomials(nvars,degree))}
    rows=[]
    for d,p in polynomials:
        for m in monomials(nvars,degree-d) if d<=degree else ():
            row=np.zeros(len(columns),dtype=np.int32)
            for a,c in p.items():
                row[columns[tuple(x+y for x,y in zip(m,a))]]=c
            rows.append(row)
    return np.array(rows)
