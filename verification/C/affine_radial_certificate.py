"""Assemble and verify a characteristic-zero static affine exclusion.

Each stored polynomial is the primitive part of an actual107-minor.
Only their exact polynomial gcds are used.  The remaining rational roots
are excluded by fresh integer determinants, with their row/column choices.
"""
import json
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from affine_radial_minors import static_matrices,modular_pivots,components,lam,x,y
BASE=Path(__file__).resolve().parent

# Check every coefficient directly from the geometric vector equation.
t=s.symbols('t');v=s.Function('v')(x,y,t);sig=s.symbols('sigma')
Q=s.exp(-sig*(x*x+y*y));V=s.Matrix([1-lam*y,lam*x]);w=s.Matrix([x,y])
A=w*V.T+V*w.T-(w.dot(V))*s.eye(2);d=s.Matrix([1-2*lam*y,2*lam*x])
grad=s.Matrix([s.diff(v,x),s.diff(v,y)])
W=s.diff(v,t)+Q*V.dot(grad)
E=s.Matrix([s.diff(W,x),s.diff(W,y)])+4*sig*Q*(A*grad+v*d)
expected=s.Matrix([
s.diff(v,x,t)+Q*((1-lam*y)*s.diff(v,x,2)+lam*x*s.diff(v,x,y)
 +(2*sig*x-6*sig*lam*x*y)*s.diff(v,x)
 +(lam+2*sig*lam*x*x-4*sig*lam*y*y+4*sig*y)*s.diff(v,y)
 +4*sig*(1-2*lam*y)*v),
s.diff(v,y,t)+Q*((1-lam*y)*s.diff(v,x,y)+lam*x*s.diff(v,y,2)
 +(-lam+4*sig*lam*x*x-2*sig*lam*y*y+2*sig*y)*s.diff(v,x)
 +(-4*sig*x+6*sig*lam*x*y)*s.diff(v,y)+8*sig*lam*x*v)])
assert all(s.expand(e)==0 for e in E-expected)
report={'operator_verified_from_geometric_vector_equation':True,'branches':[]}
for sigma in [1,-1]:
 data=[json.loads((BASE/f'affine_radial_minor_sig{sigma}_x0_y{y0}.json').read_text())for y0 in [1,2]]
 polys=[s.Poly.from_list([int(c)for c in item['primitive_full_coefficients']],lam)for item in data]
 gcd=s.gcd(*polys)
 expected_gcd=s.Poly(2*lam-1 if sigma==1 else (2*lam-1)**4*(4*lam-1),lam)
 assert gcd==expected_gcd
 exceptions=s.solve(gcd.as_expr(),lam)
 branch={'sigma':sigma,'minor_degrees':[p.degree()for p in polys],
         'exact_gcd':str(s.factor(gcd.as_expr())),
         'gcd_coefficients':[str(c)for c in gcd.all_coeffs()],
         'exceptional_determinants':[]}
 for root in exceptions:
  (A0,A1),jets,rows=static_matrices(sigma,0,3)
  M=root.q*A0+root.p*A1
  rr,cc=modular_pivots(M)
  assert len(rr)==107
  minor=M.extract(rr,cc)
  det=DomainMatrix.from_Matrix(minor).det()
  det=int(det)
  assert det!=0
  print('sigma',sigma,'lambda',root,'integer minor digits',len(str(abs(det))),flush=True)
  branch['exceptional_determinants'].append({'lambda':str(root),'x':0,'y':3,
       'integer_matrix':'denominator(lambda)*M_translation + numerator(lambda)*M_rotation',
       'selected_rows':rr,'selected_columns':cc,'determinant':str(det),
       'actual_rational_minor':str(s.Rational(det,root.q**107))})
 report['branches'].append(branch)
report['status']='EXACT_STATIC_AFFINE_RADIAL_EXCLUSION'
report['scope']='For every complex finite lambda, the static107-minors do not vanish identically in space. The smooth theorem additionally uses the universal high-jet kernel and Gaussian weight separation.'
(BASE/'affine_radial_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items()if k!='branches'},indent=2),flush=True)
