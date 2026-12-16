"""Exact integer prolongation and a determinantal lower bound for fixed-center rotation."""
from math import comb
from collections import defaultdict


def indices(order):
    return [(i, r-k-i, k) for r in range(order+1)
            for k in range(r+1) for i in range(r-k+1)]


# Each term is (dx,dy,ds, power of q, ax,ay,const), where q=e^{2-x}
# and the coefficient is q^power (ax*x+ay*y+const).
# The first terms in each equation are Xv_s or Yv_s.
equations = (
    [(1,0,1,0,0,0,1),(2,0,0,1,0,-1,0),(1,1,0,1,1,0,0),
     (1,0,0,1,0,-1,0),(0,1,0,1,1,0,1)],
    [(0,1,1,0,0,0,1),(1,1,0,1,0,-1,0),(0,2,0,1,1,0,0),
     (1,0,0,1,2,0,-1),(0,1,0,1,0,2,0),(0,0,0,1,0,0,2)],
)


def build_rows():
    jet = {a:i for i,a in enumerate(indices(7))}
    # This test point has q(2)=1 in the normalized time coordinate.
    x, y = 2, 3
    rows = []
    for I,J,K in indices(5):
        for eq in equations:
            row = defaultdict(int)
            for i,j,k,q,ax,ay,const in eq:
                for dy in range(min(1,J)+1):
                    for dx in range(I+1):
                        if dy:
                            coefficient = ay*(-q)**dx
                        else:
                            coefficient = (-q)**dx*(ax*x+ay*y+const)
                            if dx:
                                coefficient += dx*(-q)**(dx-1)*ax
                        idx = jet[i+I-dx,j+J-dy,k+K]
                        row[idx] += comb(I,dx)*comb(J,dy)*coefficient
            rows.append(row)
    return rows, len(jet)


def pivot_columns(rows, modulus):
    basis = {}
    for row in rows:
        row = {j:n % modulus for j,n in row.items() if n % modulus}
        while row:
            pivot = min(row)
            if pivot not in basis:
                inv = pow(row[pivot], -1, modulus)
                basis[pivot] = {j:(n*inv) % modulus for j,n in row.items()}
                break
            factor = row[pivot]
            for j,n in basis[pivot].items():
                value = (row.get(j,0)-factor*n) % modulus
                if value:
                    row[j] = value
                else:
                    row.pop(j,None)
    return sorted(basis)


if __name__ == "__main__":
    rows, n = build_rows()
    assert (len(rows), n)==(112,120)
    assert len(pivot_columns(rows, 101)) == 106
    print("PASS: an integer 106 by 106 subdeterminant is nonzero modulo 101.")
