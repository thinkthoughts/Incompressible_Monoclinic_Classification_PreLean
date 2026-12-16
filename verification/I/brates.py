from c import *
assert not cmode
y=qr[8]
vb=sh(vert(base))
nk=sh(diff(kr,n0))+sh(diff(ki,n0))
nj=sh(diff(jr,n0))+sh(diff(ji,n0))
U,T,Z=qr[0],qr[2],qr[5]
def sm(F):
 for w,z,g in [(U,nj,qr[7]),(Z,nk,qr[4]),(T,vb,qr[1])]:
    F=F.compose(g,g+(w-z)/(z.diff(g).LC))
 return F
def val(f,g=alg.zero):
 r,i=ev(f);x,y=ev(g)
 assert not ((r-y) and (i+x));return sm(r-y+i+x)
def hr(f,g=alg.zero):
 o=[]
 for i in [1,-1]:
    o.append(val(diff(f,h0)-i*diff(g,h1),diff(g,h0)+i*diff(f,h1)))
 return o
vals=[(kr,ki),(coords[2],-coords[5]),(coords[6],-coords[7]),(coords[2],coords[5]),(coords[6],coords[7]),(coords[3]-coords[1],),(coords[8],),(vert(base),),(diff(jr,n0),diff(ji,n0)),(diff(kr,n0),-diff(ki,n0))]
rr=[hr(*row) for row in vals]
