"""Derive the regular pole evolution from the full Euclidean complex stress."""
import sympy as S
s,w,v,g,K,mu=S.symbols("s w v g K mu",nonzero=True)
wp,gp,Kp=S.symbols("wp gp Kp")
I=S.I
d=1-w*w+2*s*w
L=S.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
N=S.Matrix([w+v,-I*(w-v),1-w*v])/(1+w*v)
M=S.Matrix([1-w*w,I*(1+w*w),-2*w])
tensor=g*M*M.T
def ds(f):return f.diff(w)*wp+f.diff(g)*gp+f.diff(s)
# r/Z=s; factor out the common Z^(i mu-1) exp(2i phi).
der=tensor.applyfunc(ds)
force=der[:,0]+(2*I*tensor+L*tensor+tensor*L.T)[:,1]/s+(I*mu*tensor-s*der)[:,2]
grad=S.Matrix([Kp,2*I*K/s,I*mu*K-s*Kp])
def ck(x):
    assert S.factor(x)==0 or S.simplify(x)==0
ck(M.dot(force)); ck(N.dot(force)+2*g*(d*wp-(1+w*w)*w/s))
kdot=K*(2*(1+w*w)/s+2*I*mu*w)/d
wdot=(1+w*w)*w/(s*d)-K*(I*mu-2+4*w/s+(I*mu+2)*w*w)/(2*g*d*d)
gdot=((kdot+2*K/s)/2+2*g*((w-s)*wdot+w*w/s+I*mu*w))/d
res=(force-grad).subs({Kp:kdot,wp:wdot,gp:gdot},simultaneous=True)
for component in res:ck(component)
a,b=S.symbols("a b")
rule={w:s*a,K:s*s*b}
d0=d.subs(rule)
da=a*a*(a-1)/d0-b*(I*mu-2+4*a+(I*mu+2)*s*s*a*a)/(4*g*d0*d0)
db=b*(2*a*a-2*a+I*mu*a)/d0
dg=(b+s*s*db/2+g*((a-1)*(a+2*s*s*da)+a*a+I*mu*a))/d0
ck(wdot.subs(rule)-a-2*s*s*da)
ck(kdot.subs(rule)-2*s*b-2*s**3*db)
ck(gdot.subs(rule)-2*s*dg)
print("All three Cartesian divergence components and the regular s^2 equations agree identically.")
