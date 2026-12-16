import sympy as S,time,pickle
from pathlib import Path
t,x,y,h=S.symbols('t x y h')
P=16*(h+t*x/2)**2+4*(1+4*t)*(x*x+y*y)+(-5-30*t+32*t*t)*y+2+16*t-60*t*t+16*t**3
Evec=[-2*t*(t+1),h-(5*t-1)*x/2-2*x*y,x*x-y*y-(3*t-S.Rational(1,2))*y+t+S.Rational(1,4),((2+13*t-3*t*t-4*t*y)*x+(4-26*t-16*y)*h)/4]
Fvec=[0,x*x-y*y-(2*t+1)*y/2+t+S.Rational(1,4),h+(3*t+1)*x/2+2*x*y,(-4-25*t+4*y+12*t*t+18*t*y+32*h*x+4*t*t*y+12*t*x*x+4*t*y*y)/8]
D=lambda f,v:S.cancel(sum(S.diff(f,z)*c for z,c in zip([t,x,y,h],v)))
print('square remainder=',S.factor(2+16*t-60*t*t+16*t**3-(-5-30*t+32*t*t)**2/(16*(1+4*t))),flush=True)
ps=[S.expand(P)]
for k in range(5):
 st=time.time();g=S.groebner(ps,h,y,x,domain=S.QQ.frac_field(t),order='grevlex')
 print('stage',k,'seconds',time.time()-st,'gb',len(g.polys),'degrees',[q.total_degree() for q in g.polys],flush=True)
 if len(g.polys)==1 and g.polys[0].as_expr()==1:break
 new=[]
 for f in g.polys:
  for v in [Evec,Fvec]:
   rem=g.reduce(D(f.as_expr(),v))[1]
   if rem:new.append(S.fraction(S.cancel(rem))[0])
 print('new remainders',len(new),flush=True)
 if not new:break
 ps=[z.as_expr() for z in g.polys]+new
with open(Path(__file__).with_suffix('.pkl'),'wb') as ff:pickle.dump({'P':P,'E':Evec,'F':Fvec,'g':g,'ps':ps},ff)
assert len(g.polys)==1 and g.polys[0].as_expr()==1
print('Verified unit differential ideal over QQ(t).',flush=True)
