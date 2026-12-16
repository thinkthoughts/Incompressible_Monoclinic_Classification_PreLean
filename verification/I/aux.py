from crates import *
def gp(f):
 return sm(f).compose(zz,zz+4*s).compose(hh,hh+4*d*s)
def sw(f):
 return gp(sh(f))
cuts=[{a:0,b:0,e:2,j:0,d:-1,uu:0,ww:0,zz:-4,hh:-4},{a:1,b:-1,e:4,j:0,d:-1,uu:0,ww:0,zz:-6,hh:-6},{b:0,e:0,j:0,d:0,uu:0,ww:0,hh:0}]
def evalc(f,i):
 for z,x in cuts[i].items():
    if z:f=f.compose(z,A(x))
 return f
