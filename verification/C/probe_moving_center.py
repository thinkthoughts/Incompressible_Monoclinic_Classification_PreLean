"""Ordinary Codazzi jet matrices for exponential pressure leaves.

The center a(s)+i b(s) is arbitrary.  All calculations below are modular
reconnaissance, not a smooth-solvability assertion or a proof of exclusion.
"""
from math import comb
from collections import defaultdict
import json

def indices(order):
    return [(i,r-k-i,k) for r in range(order+1)
            for k in range(r+1) for i in range(r-k+1)]

# coefficient q^p (ax*(x-a(s))+ay*(y-b(s))+c), q=exp(-x).
EQUATIONS=(
 [(1,0,1,0,0,0,1),(2,0,0,1,0,-1,0),(1,1,0,1,1,0,0),
  (1,0,0,1,0,-1,0),(0,1,0,1,1,0,1)],
 [(0,1,1,0,0,0,1),(1,1,0,1,0,-1,0),(0,2,0,1,1,0,0),
  (1,0,0,1,2,0,-1),(0,1,0,1,0,2,0),(0,0,0,1,0,0,2)]
)

def matrix(N=7,x=2,y=3,q=1,aa=(),bb=()):
    jets=indices(N);jet={a:i for i,a in enumerate(jets)}
    aa=list(aa)+[0]*(N+1-len(aa));bb=list(bb)+[0]*(N+1-len(bb))
    rows=[]
    for I,J,K in indices(N-2):
        for eq in EQUATIONS:
            row=defaultdict(int)
            for i,j,k,p,ax,ay,c in eq:
                for dt in range(K+1):
                    for dy in range(min(1,J)+1):
                        for dx in range(I+1):
                            if dt:
                                coef=0 if dy else (-p)**dx*(-ax*aa[dt]-ay*bb[dt])
                            elif dy:
                                coef=ay*(-p)**dx
                            else:
                                coef=(-p)**dx*(ax*(x-aa[0])+ay*(y-bb[0])+c)
                                if dx:
                                    coef+=dx*(-p)**(dx-1)*ax
                            coef*=q**p*comb(I,dx)*comb(J,dy)*comb(K,dt)
                            row[jet[i+I-dx,j+J-dy,k+K-dt]]+=coef
            rows.append({j:v for j,v in row.items() if v})
    return rows,jets

def rowbasis(rows,p=32009):
    bas={}
    for orig in rows:
        row={j:v%p for j,v in orig.items() if v%p}
        while row:
            j=min(row)
            if j not in bas:
                inv=pow(row[j],-1,p)
                bas[j]={k:v*inv%p for k,v in row.items()}
                break
            r=row[j]
            for k,v in bas[j].items():
                t=(row.get(k,0)-r*v)%p
                if t:row[k]=t
                else:row.pop(k,None)
    return bas

def residual(row,bas,p=32009):
    row={j:v%p for j,v in row.items() if v%p}
    while row:
        j=min(row)
        if j not in bas:return row
        r=row[j]
        for k,v in bas[j].items():
            t=(row.get(k,0)-r*v)%p
            if t:row[k]=t
            else:row.pop(k,None)
    return row

if __name__=='__main__':
    out=[]
    for aa,bb in [([],[]),([0,1],[]),([],[0,1]),([0,1],[0,1]),
                  ([0,1,2,3,4,5],[0,2,4,3,6,4]),([0,0,1],[]),([], [0,0,1])]:
        rows,jets=matrix(aa=aa,bb=bb);b=rowbasis(rows)
        out.append({'a_jets':aa,'b_jets':bb,'rank':len(b),
                    'v_in_rowspan':not bool(residual({0:1},b))})
    print(json.dumps(out,indent=2))
    open('moving_center_probe.json','w').write(json.dumps(out,indent=2)+'\n')
