"""Independent rational audit of the moving-center Codazzi certificate.

The matrix is built from Taylor polynomials of the operator coefficients,
not the production builder's closed product-rule formula.  All checks here
are in characteristic zero.  The accompanying note proves the universal
high-jet kernel and the exponential-polynomial step.
"""
from pathlib import Path
from math import factorial, comb
import json, sys
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

BASE=Path(__file__).resolve().parent
RR,dx,dy,dt=ring('dx,dy,dt',QQ)
def indices(N):
    return [(i,total-k-i,k)for total in range(N+1)
            for k in range(total+1)for i in range(total-k+1)]
def trunc(poly,N):
    return RR.from_dict({a:c for a,c in poly.items() if sum(a)<=N})
def independent_matrix(N=7,x=2,y=3,q=1,aa=(),bb=()):
    aa=list(aa)+[0]*(N+1-len(aa));bb=list(bb)+[0]*(N+1-len(bb))
    a=sum((QQ.convert(aa[k])*dt**k/factorial(k)for k in range(N+1)),RR.zero)
    b=sum((QQ.convert(bb[k])*dt**k/factorial(k)for k in range(N+1)),RR.zero)
    u=x+dx-a;z=y+dy-b
    qt=QQ.convert(q)*sum(((-dx)**j/factorial(j)for j in range(N+1)),RR.zero)
    operators=[{(1,0,1):RR.one,(2,0,0):-qt*z,(1,1,0):qt*u,
                (1,0,0):-qt*z,(0,1,0):qt*(u+1)},
               {(0,1,1):RR.one,(1,1,0):-qt*z,(0,2,0):qt*u,
                (1,0,0):qt*(2*u-1),(0,1,0):2*qt*z,(0,0,0):2*qt}]
    jets=indices(N);col={a:j for j,a in enumerate(jets)}
    rows=[]
    for I,J,K in indices(N-2):
        for op in operators:
            row={}
            for (i,j,k),c in op.items():
                for (p,r,t),co in c.items():
                    if p>I or r>J or t>K:continue
                    val=co*factorial(p)*factorial(r)*factorial(t)
                    val*=comb(I,p)*comb(J,r)*comb(K,t)
                    vcol=col[i+I-p,j+J-r,k+K-t]
                    row[vcol]=row.get(vcol,QQ.zero)+val
            rows.append({j:QQ.to_sympy(c)for j,c in row.items()if c})
    M=s.MutableSparseMatrix(len(rows),len(jets),
        {(i,j):c for i,row in enumerate(rows)for j,c in row.items()})
    return M,jets

# Independent check of the exact differential-operator syzygy.
x,y,t=s.symbols('x y t',real=True);aa=s.Function('a')(t);bb=s.Function('b')(t)
q=s.exp(-x);u=x-aa;z=y-bb
ops=[{(1,0,1):1,(2,0,0):-q*z,(1,1,0):q*u,(1,0,0):-q*z,(0,1,0):q*(u+1)},
     {(0,1,1):1,(1,1,0):-q*z,(0,2,0):q*u,(1,0,0):q*(2*u-1),
      (0,1,0):2*q*z,(0,0,0):2*q}]
def differentiate_operator(op,axis):
    result={}
    for a,c in op.items():
        b=list(a);b[axis]+=1;b=tuple(b)
        result[b]=result.get(b,0)+c
        result[a]=result.get(a,0)+s.diff(c,[x,y,t][axis])
    return result
d1=differentiate_operator(ops[0],1);d2=differentiate_operator(ops[1],0)
syzygy={a:s.simplify(d1.get(a,0)-d2.get(a,0))for a in set(d1)|set(d2)}
expected={(2,0,0):-2*q*u,(1,1,0):-4*q*z,(0,2,0):2*q*u,
          (1,0,0):2*q*(u-3),(0,1,0):2*q*z,(0,0,0):2*q}
assert all(s.simplify(syzygy.get(a,0)-expected.get(a,0))==0
           for a in set(syzygy)|set(expected))

# Compare the two independent matrix constructions at nontrivial real data.
sys.path.insert(0,str(BASE))
from probe_moving_center import matrix as production_matrix
testdata=dict(x=s.Rational(7,3),y=s.Rational(-5,4),q=s.Rational(2,3),
              aa=[1,2,-3,4,5,-6],bb=[-2,3,2,-5,4,7])
Mtest,jets=independent_matrix(**testdata)
prod,_=production_matrix(**testdata)
Mprod=s.MutableSparseMatrix(len(prod),len(jets),
    {(i,j):v for i,r in enumerate(prod)for j,v in r.items()})
assert Mtest==Mprod

# Verify the q-scaling exactly at the same arbitrary rational point.
q0=testdata['q'];scaled_data=dict(testdata,q=1,
    aa=[a/q0**r for r,a in enumerate(testdata['aa'])],
    bb=[b/q0**r for r,b in enumerate(testdata['bb'])])
Mscaled,_=independent_matrix(**scaled_data)
for row,(I,J,K) in enumerate(a for a in indices(5)for _ in range(2)):
    for col,(i,j,k)in enumerate(jets):
        assert Mtest[row,col]*q0**(k-K-1)==Mscaled[row,col]

# The universal thirteenth kernel element, including arbitrary center jets.
f=dt**5/factorial(5)-2*QQ.convert(q0)*dy*dt**6/factorial(6)
fv=s.Matrix([QQ.to_sympy(f.get(a,QQ.zero))*factorial(a[0])*factorial(a[1])*factorial(a[2])
             for a in jets])
assert Mtest*fv==s.zeros(Mtest.rows,1)

M0,jets=independent_matrix()
Ma=independent_matrix(aa=[0,1])[0]-M0
Mb=independent_matrix(bb=[0,1])[0]-M0
# Exact normalized spatial jet of 1/r; no radical simplification is needed.
u=(4*dx+6*dy+dx*dx+dy*dy)/13
fp=RR.zero;power=RR.one
for j in range(8):
    fp+=QQ.convert(s.binomial(s.Rational(-1,2),j))*power
    power=trunc(power*u,7)
fp=trunc(fp,7)
k=s.Matrix([QQ.to_sympy(fp.get(a,QQ.zero))*factorial(a[0])*factorial(a[1])*factorial(a[2])
            for a in jets])
assert k[0]==1 and M0*k==s.zeros(M0.rows,1)
print('independent operators, scaling and physical kernel verified',flush=True)
L=s.Matrix.hstack(*M0.T.nullspace()).T
assert L.rows==6 and L*M0==s.zeros(6,120)
T=L*s.Matrix.hstack(Ma*k,Mb*k)
minor=s.factor(T[:2,:].det())
assert minor==s.Rational(-29081195392,17001877763)
expected=json.loads((BASE/'moving_center_tangent.json').read_text())
assert [[str(c)for c in T.row(i)]for i in range(T.rows)]==expected['tangent_obstruction']
out={'status':'EXACT_Q_AUDIT_PASSED','operator_syzygy_verified':True,
     'independent_matrix_matches_production':True,
     'q_scaling_verified_at_nontrivial_rational_data':True,
     'universal_degree5_kernel_example_verified':True,
     'base_matrix_shape':list(M0.shape),'base_matrix_rank':M0.rows-L.rows,
     'base_left_kernel_dimension':L.rows,'tangent_rank':2,
     'tangent_first_two_rows_minor':str(minor),
     'tangent_matrix_matches_production_exactly':True,
     'scope':'The universal high-kernel and exponential-separation proofs are given in the accompanying mathematical audit note.'}
(BASE/'moving_center_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
