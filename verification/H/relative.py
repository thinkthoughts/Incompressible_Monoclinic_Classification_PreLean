from frame import sp,x,X,Y,L,rhs,phase
I=sp.I
B=sp.Matrix([[1,1,0],[I,-I,0],[0,0,I]])
d,e,g,h,p,l,s,t,k=sp.symbols("d e g h p l s t k")
a=sp.symbols('a:3');b=sp.symbols('b:3')
# x0-x4 = d, x3-x1=i*e, K+/i=k
M=sp.Matrix([[(t+d)/2,I*(d-k-e)/2,I*p],[I*(d-k+e)/2,(t-d)/2,l],[I*g,h,s]])
D=B.T.inv()*sp.Matrix.vstack(*[(a[j]*M-b[j]*I*phase(M)).reshape(1,9) for j in range(3)])
EQ=(L*sp.Matrix(list(D))-rhs.subs(dict(zip(x,list(M))))).applyfunc(sp.expand)
z=[-1,1,0]
C={}
for i,j in [(0,1),(0,2),(1,2)]:
 u,v=B[:,i],B[:,j]
 C[i,j]=(B.inv()*((M.T*u).cross(v)-(M.T*v).cross(u))).applyfunc(sp.expand)
 for w in (a,b):
    EQ=EQ.col_join(sp.Matrix([(a[i]+z[j]*b[i])*w[j]-(a[j]+z[i]*b[j])*w[i]-C[i,j].dot(sp.Matrix(w))]))
