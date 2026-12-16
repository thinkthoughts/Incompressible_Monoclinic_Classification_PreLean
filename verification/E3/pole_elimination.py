"""Taylor coefficients through t^2 at the twice-winding pole. All eliminations over QQ."""
import sympy as S

A,B,H,J,mu=S.symbols("A B H J mu",real=True)
I=S.I

def exp(x):return S.expand(x)
def re(x):return exp(S.re(x))
def im(x):return exp(S.im(x))
def mul(*args):
    # Multiply finite Taylor lists, retaining degrees 0,1,2.
    out=[1,0,0]
    for vals in args:
        out=[exp(sum(out[i]*vals[k-i] for i in range(k+1))) for k in range(3)]
    return out

def rows(A,B,H,J,mu):
    a=A+I*B; b=H+I*J; m=I*mu
    d1=2*a-a*a; F=m-2+4*a
    a1=exp(a*a*(a-1)-b*F/4)
    b1=exp(b*(2*a*a-2*a+m*a))
    U=2*a*a-a+m*a
    g1=exp(b+U)
    a2=exp(((3*a*a-2*a)*a1-a*a*(a-1)*d1
            -(b1*F+b*(4*a1+(m+2)*a*a)-b*F*(g1+2*d1))/4)/2)
    g2=exp((3*b1/2+g1*U+(6*a-3+m)*a1-d1*g1)/2)
    u=exp(a*S.conjugate(a)); u1=2*re(S.conjugate(a)*a1)
    hnum=[1,2*A-u,2*re(a1)-u1]
    pnum=[2*A-1,2*re(a1)+u,2*re(a2)+u1]
    cross=[2*B,2*im(a1),2*im(a2)]
    length_inv_sq=[1,-2*u,exp(3*u*u-2*u1)]
    hp=mul(hnum,pnum,[1,-1,1],length_inv_sq)
    hh=mul(hnum,hnum,[1,-1,1],length_inv_sq)
    E=mul(pnum,cross,length_inv_sq)
    hcross=mul(hnum,cross,length_inv_sq)
    radial=[exp((2+2*k)*hp[k]+(2*k-1)*hp[k-1]+3*hh[k]) if k else exp(2*hp[0]+3*hh[0]) for k in range(3)]
    azimuth=[exp((4+2*k)*E[k]+(2*k-1)*E[k-1]+3*hcross[k]) if k else exp(4*E[0]+3*hcross[0]) for k in range(3)]
    norm=mul([1,g1,g2],[1,S.conjugate(g1),S.conjugate(g2)],[1,4*u,exp(6*u*u+4*u1)])
    return radial,azimuth,norm

def ck(x):assert S.expand(x)==0
# The first order reductions also cover A=0 and zero axial spin.
r,z,n=rows(A,B,H,J,mu)
ck(r[0]-(1+4*A));ck(z[0]-2*B*(8*A-1))
value=A-4*A*A+B*mu
ck(n[1]-2*(H-value))
ck(r[1].subs({B:0,H:value.subs(B,0)})-2*(A*(4*A-1)*(2*A-1)+J*mu))
ck(z[1].subs({B:0,H:value.subs(B,0)})-3*(4*A-1)*(A*(4*A-1)*mu+(2-4*A)*J)/2)
r0=r[2].subs({A:S.Rational(1,4),B:0,H:0,mu:0})
ck(r0-3*(128*J**2+1)/128)
subs={A:S.Rational(1,8),H:S.Rational(1,16)+B*mu}
eq=[S.expand(x.subs(subs)) for x in [r[1],z[1],n[2],r[2],z[2]]]
first=[S.resultant(eq[0],f,J) for f in eq[1:]]
second=[S.resultant(first[0],f,mu) for f in first[1:]]
g=S.Poly(S.gcd_list(second),B).monic().as_expr()
ck(g-B**2*(B-S.Rational(1,8))**2*(B+S.Rational(1,8))**2)
for v in [S.Rational(1,8),-S.Rational(1,8)]:
    basis=S.groebner([e.subs(B,v) for e in eq],J,mu,domain=S.QQ)
    assert list(basis)==[1]
print("Trace, axial flux and modulus coefficients regenerated from the regular pole ODE.")
print("Zero imaginary tilt: remaining radial coefficient 3(128 J^2+1)/128.")
print("Nonzero imaginary tilt: monic gcd B^2(B-1/8)^2(B+1/8)^2; both exceptional Groebner bases are [1].")
