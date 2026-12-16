from quotient_polynomials import *
for p,chart in [(1009,'exponential'),(1019,'cayley')]:
    R=generate(5,p,chart)
    for d in (3,4,5):
        M=degree_matrix(R,3,d)
        r=sp.polys.matrices.DomainMatrix.from_Matrix(sp.Matrix(M.tolist())).convert_to(sp.GF(p)).rank()
        print(p, chart, M.shape, r)
        assert r=={3:3,4:13,5:21}[d]
