from input import *
def H(a,f):return diff(f,a)
def vert(f):return diff(f,V)
g0=2*(coords[3]-coords[1])
M=[t];P0=[base]; L0=[];G0=[]
for i,u in enumerate([h0,h1]):
 c=brackets[i,2]
 A=[x-c[0]*a-c[1]*b-c[2]*z for x,a,b,z in zip(comm(u,n0),h0,h1,n0)]
 C=[x-c[2]*v for x,v in zip(comm(u,V),V)]
 L0.append(-C[17]);G0.append(-A[17])
 ht=H(u,t)
 u0=H(u,base)-L0[i]*base-t*G0[i]
 M.append(ht);P0.append(u0)
 for k in range(18,23):
    M.append(C[k]-C[17]*V[k]);P0.append(-A[k]+A[17]*V[k])
# The fourth-order readings of interest are actual multipliers of w.
assert M[0]==t and M[2]==dm and M[8]+M[1]==dn
