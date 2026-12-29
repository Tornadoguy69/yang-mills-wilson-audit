"""Exact finite arm laws for the spatial exchange and its near projection."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def check(w, f, k, normalized):
    n, r = len(w), len(f)
    K = list(map(sum, w))
    Z = sum(t*t for t in K)
    h = [sum(a*b for a, b in zip(row, f))/m for row, m in zip(w, K)]
    g = [b-sum(c*d for c, d in zip(row, k))/m for b, row, m in zip(h, w, K)]

    def M(i, j):
        return K[i]*K[j]/Z if normalized else Q(1+i+j, 3)

    for corr, vec in ((0, h), (1, g)):
        out = [Q(0)]*n
        full = projected = mean = 0
        for i, j, x, y in product(range(n), range(n), range(r), range(r)):
            signed = (f[x]+corr*k[y])*M(i, j)*(w[j][y]/w[i][y]-w[j][x]/w[i][x])
            p = w[i][x]*w[i][y]/Z
            mean += p*signed
            full += p*(h[i]-k[y])*signed
            projected += p*g[i]*signed
            out[i] += Z*p*signed/K[i]**2
        assert mean == 0
        assert all(out[i] == sum(M(i, j)*K[j]/K[i]*(vec[i]-vec[j])
                                 for j in range(n)) for i in range(n))
        square = sum(M(i, j)*K[i]*K[j]*(vec[i]-vec[j])**2
                     for i, j in product(range(n), repeat=2))/(2*Z)
        assert (projected if corr else full) == square
        if normalized:
            avg = sum(m*m*b for m, b in zip(K, vec))/Z
            assert all(a == b-avg for a, b in zip(out, vec))


def obstruction():
    labels = list(product((-1, 1), repeat=2))
    w = [[(1+Q(u*x+v*y, 4)+Q(u*y+v*x+u*v*x*y, 8))/4
          for x, y in labels] for u, v in labels]
    assert min(map(min, w)) > 0 and all(sum(row) == 1 for row in w)

    def apply(t):
        return [sum(a*b for a, b in zip(row, t)) for row in w]

    for b in (59, 60):
        h = [4*u+b*v for u, v in labels]
        f = [Q(8, 3)*((8-b)*u+(2*b-4)*v) for u, v in labels]
        assert apply(f) == h
        k = apply(h)
        g = [x-y for x, y in zip(h, apply(k))]
        assert sum(t*u for t, (u, v) in zip(g, labels))/4 == Q(59-b, 16)
        for v in (-1, 1):
            check([row for row, pair in zip(w, labels) if pair[1] == v], f, k, True)


if __name__ == "__main__":
    rng = Random(55)
    for i in range(64):
        w = [[Q(rng.randrange(1, 14)) for _ in range(3)] for _ in range(4)]
        f, k = [[Q(rng.randrange(-9, 10)) for _ in range(3)] for _ in range(2)]
        for normalized in (False, True):
            check(w, f, k, normalized)
    obstruction()
    print("PASS 128 arm tests plus zero and negative uncorrected projections")
