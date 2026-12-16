from c import *
assert cmode
uu,ww,zz,hh=qr[0],qr[1],qr[2],qr[5]
def red(f,g=alg.zero):
 r,i=ev(f);m,n=ev(g);assert not((r-n) and (i+m));return r-n+i+m
nv=[(diff(f,n0),diff(g,n0)) for f,g in [(jr,ji),(jr,-ji),(kr,ki),(kr,-ki)]]
U,W,Z,HN=[red(*p) for p in nv]
def sm(F):
 v=(U-uu)+(W-ww);h=(U-uu)-(W-ww)
 t=(Z-zz)+(HN-hh);r=(Z-zz)-(HN-hh)
 for z,g in [(v,qr[7]),(h,qr[6]),(r,qr[4]),(t,qr[3])]:
    F=F.compose(g,g-z/z.diff(g).LC)
 return F
def hr(f,g=alg.zero):
 return [sm(red(diff(f,h0)-i*diff(g,h1),diff(g,h0)+i*diff(f,h1))) for i in [1,-1]]
vals=[(kr,ki),(kr,-ki),(coords[2],coords[5]),(coords[2],-coords[5]),(coords[3]-coords[1],),(coords[8],)]+nv
rr=[hr(*row) for row in vals]
