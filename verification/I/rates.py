import sympy as sp
a,b,d,e,s,U,W,Z,Y=sp.symbols('a b d e s U W Z Y')
v=[a,b,d,e,s,U,W,Z,Y]
z=Z+4*s;h=Y+4*d*s
u=-2*b+U
hp=[3*a**2-e-Z/2,-a*b-d-e**2/4,2*a*d-W,2*(-4*b+U),(4*a*s+U)/2,a*U,12*a**2*d-2*a*W+12*b**2-3*b*U-d*Z-Y,4*(-a*e+a*z-4*b+2*U),16*a*d*e+24*a*d*s-2*a*h-20*b*d-3*b*e**2+4*d*U-4*e*W-4*W*s]
hm=[a*b+d+e**2/4,-3*b**2-d*e+Y/2,-2*b*d,2*(-4*a*d+W),-(4*b*s+W)/2,-12*a**2*d+3*a*W-12*b**2+2*b*U+d*Z+Y,-b*W,20*a*d+3*a*e**2+16*b*e+2*b*z-24*b*s-4*e*U+4*U*s-4*W,-4*(-4*a*d**2+b*d*e+b*h+2*d*W)]
for H,l in [(hp,2*a),(hm,u)]:
 H[7]-=4*(l*s+H[4])
 H[8]-=4*(H[2]*s+d*H[4])
 for i in range(9):H[i]=sp.expand(H[i]-(1+(i>=5))*l*v[i])
weights=[1,3,4,2,2,3,5,2,6]
for l,Q in [(1,hp),(3,hm)]:
 for w,f in zip(weights,Q):
    assert all(sum(x*y for x,y in zip(weights,m))==l+w for m in sp.Poly(f,*v).monoms()) if f else True
# [m,mb] has horizontal coefficients -b,-a. After slicing these become -b+u,-3a.
def D(f,H):
 return sp.expand(sum(sp.diff(f,r)*z for r,z in zip(v,H)))
rels=[sp.expand(D(y,hp)-D(x,hm)-(-b+u)*x+3*a*y) for x,y in zip(hp,hm)]
if __name__=='__main__':
 print(hp);print(hm)
 for z in rels:print(sp.factor(z))

