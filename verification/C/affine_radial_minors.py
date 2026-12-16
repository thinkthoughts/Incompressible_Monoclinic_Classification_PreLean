"""Exact polynomial minors of static radial-affine Codazzi matrices.

Modular pivots only SELECT the minors. Their determinants are over Z[lam].
"""
import json, sys, time
from pathlib import Path
from math import comb
import sympy as s
from sympy.polys.matrices import DomainMatrix
BASE=Path(__file__).resolve().parent
x,y,lam=s.symbols('x y lam')
def indices(N):
 return [(i,total-k-i,k)for total in range(N+1)for k in range(total+1)for i in range(total-k+1)]
def static_matrices(sig=1,x0=0,y0=1,N=7):
 jets=indices(N);cols={a:j for j,a in enumerate(jets)}
 equations=[
 [((1,0,1),1,0),((2,0,0),1-lam*y,1),((1,1,0),lam*x,1),
 ((1,0,0),2*sig*x-6*sig*lam*x*y,1),
 ((0,1,0),lam+2*sig*lam*x*x-4*sig*lam*y*y+4*sig*y,1),
 ((0,0,0),4*sig*(1-2*lam*y),1)],
 [((0,1,1),1,0),((1,1,0),1-lam*y,1),((0,2,0),lam*x,1),
 ((1,0,0),-lam+4*sig*lam*x*x-2*sig*lam*y*y+2*sig*y,1),
 ((0,1,0),-4*sig*x+6*sig*lam*x*y,1),((0,0,0),8*sig*lam*x,1)]]
 coeff={}
 for eq in equations:
  for _,p,qp in eq:
   p=s.Poly(p,x,y,lam)
   for I in range(N-1):
    pp=p
    for _ in range(I):pp=pp.diff(x)-2*sig*qp*s.Poly(x,x,y,lam)*pp
    for J in range(N-1-I):
     qq=pp
     for _ in range(J):qq=qq.diff(y)-2*sig*qp*s.Poly(y,x,y,lam)*qq
     val=s.Poly(qq.eval({x:x0,y:y0}),lam)
     coeff[str(p.as_expr()),qp,I,J]=(int(val.nth(0)),int(val.nth(1)))
 vals=[{},{}];rowmeta=[]
 for I,J,K in indices(N-2):
  for eqnum,eq in enumerate(equations):
   ri=len(rowmeta);rowmeta.append((I,J,K,eqnum))
   for (a,b,c),p,qp in eq:
    p=s.Poly(p,x,y,lam)
    for ii in range(I+1):
     for jj in range(J+1):
      cc=cols[a+I-ii,b+J-jj,c+K]
      pair=coeff[str(p.as_expr()),qp,ii,jj]
      for side in range(2):
       v=comb(I,ii)*comb(J,jj)*pair[side]
       if v:vals[side][ri,cc]=vals[side].get((ri,cc),0)+v
 matrices=[s.MutableSparseMatrix(len(rowmeta),len(jets),v)for v in vals]
 return matrices,jets,rowmeta
def modular_pivots(M,p=32009):
 basis={};chosen=[]
 for ri in range(M.rows):
  row={j:int(M[ri,j])%p for j in range(M.cols)if M[ri,j]%p}
  while row:
   j=min(row)
   if j not in basis:
    iv=pow(row[j],-1,p);basis[j]={k:v*iv%p for k,v in row.items()}
    chosen.append(ri);break
   scale=row[j]
   for k,v in basis[j].items():
    v=(row.get(k,0)-scale*v)%p
    if v:row[k]=v
    else:row.pop(k,None)
 return chosen,list(basis)
def components(A,B):
 adjacency={i:set()for i in range(A.rows+A.cols)}
 for i in range(A.rows):
  for j in range(A.cols):
   if A[i,j] or B[i,j]:
    adjacency[i].add(A.rows+j);adjacency[A.rows+j].add(i)
 unseen=set(adjacency);out=[]
 while unseen:
  stack=[min(unseen)];component=set()
  while stack:
   v=stack.pop()
   if v in component:continue
   component.add(v);stack+=list(adjacency[v]-component)
  unseen-=component
  out.append((sorted(v for v in component if v<A.rows),sorted(v-A.rows for v in component if v>=A.rows)))
 return out
def certificate(sig,x0,y0):
 started=time.time();(A,B),jets,rowmeta=static_matrices(sig,x0,y0)
 rr,cc=modular_pivots(A)
 print('matrix',sig,x0,y0,'rank_at_lambda0',len(rr),flush=True)
 assert len(rr)==107
 A=A.extract(rr,cc);B=B.extract(rr,cc)
 blocks=components(A,B)
 print('blocks',[(len(r),len(c))for r,c in blocks],flush=True)
 polynomials=[];contents=[]
 for br,bc in blocks:
  assert len(br)==len(bc)
  dm=DomainMatrix.from_Matrix(A.extract(br,bc)+lam*B.extract(br,bc))
  determinant=dm.det()
  polynomial=s.Poly(dm.domain.to_sympy(determinant),lam)
  content,primitive=polynomial.primitive()
  print('block determinant',len(br),'degree',primitive.degree(),'elapsed',round(time.time()-started,2),flush=True)
  polynomials.append(primitive)
  contents.append(content)
 full=s.Poly(s.prod(p.as_expr()for p in polynomials),lam).primitive()[1]
 row_order=[i for br,bc in blocks for i in br]
 col_order=[i for br,bc in blocks for i in bc]
 sign=(-1)**sum(order[i]>order[j] for order in [row_order,col_order]
                 for i in range(len(order))for j in range(i+1,len(order)))
 report={'sigma':sig,'x':x0,'y':y0,'selected_rows':rr,'selected_columns':cc,
 'block_sizes':[len(r)for r,c in blocks],
 'primitive_block_coefficients':[[str(c)for c in p.all_coeffs()]for p in polynomials],
 'block_contents':[str(c)for c in contents],
 'block_permutation_sign':sign,
 'actual_minor_factorization':str(sign*s.prod(contents)*s.factor(full.as_expr())),
 'primitive_minor_factorization':str(s.factor(full.as_expr())),
 'primitive_full_coefficients':[str(c)for c in full.all_coeffs()],
 'degree':full.degree(),'constant_nonzero':bool(full.nth(0)),'elapsed_seconds':round(time.time()-started,2)}
 path=BASE/f'affine_radial_minor_sig{sig}_x{x0}_y{y0}.json'
 path.write_text(json.dumps(report,indent=2)+'\n')
 return full
if __name__=='__main__':
 sig=int(sys.argv[1])if len(sys.argv)>1 else 1
 y0=int(sys.argv[2])if len(sys.argv)>2 else 1
 certificate(sig,0,y0)
