"""Independent reconstruction from Appendix E, a>0. Restore absent input for small check."""
import sympy as s
l,t,a,B,C,w=variables=s.symbols('l t a B C w')
A=-2*l*t/a
def om(u,v,z): return s.Matrix([[0,-u,v],[u,0,z],[-v,-z,0]])
O=[om(A,l,t),om(B,-t,l),om(C,a,0)]
pairs=[(0,1),(0,2),(1,2)]
br={(i,j):O[i][:,j]-O[j][:,i] for i,j in pairs}
def der(i,f):
 return sum(f.diff(v)*closed[i][v] for v in variables)
def bracket(i,j,v):
 return s.cancel(der(i,closed[j][v])-der(j,closed[i][v])-sum(b*closed[k][v] for k,b in enumerate(br[i,j])))
def curv(i,j):
 T=O[j].applyfunc(lambda f:der(i,f))-O[i].applyfunc(lambda f:der(j,f))+O[i]*O[j]-O[j]*O[i]
 for b,M in zip(br[i,j],O): T-=b*M
 return [s.cancel(T[k,h]) for k,h in pairs]
d=s.symbols('d:9')
closed=[dict(zip(variables,tuple(x)+d[i*3:i*3+3])) for i,x in enumerate([(w,(5*t-C)*a/2,a*(B+a)),((C-t)*a/2,w,2*l*t),(a*B-l*l+t*t,-4*l*t,2*w-3*l*a)])]
eq=sum([curv(i,j)+[bracket(i,j,v) for v in (l,t,a)] for i,j in pairs],[])
sol=s.solve(eq,d,dict=True)
assert len(sol)==1 and len(sol[0])==9
closed=[{v:s.factor(f.subs(sol[0])) for v,f in c.items()} for c in closed]
assert all(x==0 for i,j in pairs for x in curv(i,j))
polys=[bracket(i,j,v).as_numer_denom()[0] for i,j in pairs for v in (B,C,w)]
if __name__=='__main__': print(*polys,sep='\n')
