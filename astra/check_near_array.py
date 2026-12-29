"""Rational checks for the dyadic rank argument and near-only reveal signs."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def project(p, f, n):
    mass, total = defaultdict(F), defaultdict(F)
    for x, w in p.items():
        mass[x[:n]] += w
        total[x[:n]] += w*f[x]
    return {x: total[x[:n]]/mass[x[:n]] for x in p}


def test(n):
    w = {x: 1+sum(i for i, t in enumerate(x, 1) if t > 0)
         for x in product((-1, 1), repeat=n)}
    Z = sum(w.values())
    p = {x: F(y, Z) for x, y in w.items()}

    def inner(a, b):
        return sum(p[x]*a[x]*b[x] for x in p)

    def inc(f, i):
        a, b = project(p, f, i), project(p, f, i-1)
        return {x: a[x]-b[x] for x in p}

    W = []
    for i in range(1, n+1):
        source = {x: F(x[i-1]+x[i % n]*x[0], 2) for x in p}
        d = inc(source, i)
        b = {x: (s > 0)-(s < 0) for x, s in d.items()}
        mark = inc(b, i)
        assert inner(mark, source) == sum(p[x]*abs(d[x]) for x in p)
        assert all(inner(mark, old) == 0 for old in W)
        assert inner(mark, mark) <= 1
        W.append(mark)


def ranks(k):
    r = 4*8**k
    assert r+4*8**(k+1) == 36*8**k
    assert (36*8**k)*(F(1, 4**k)+F(1, 4**(k+1)))**2 == F(15, 2)**2/2**k
    # Exact inequality 2+7.5/(1-1/sqrt(2)) < 28.
    assert F(15, 2)**2*2 < (28-2-15)**2


if __name__ == "__main__":
    for n in range(2, 9):
        test(n)
    for k in range(40):
        ranks(k)
    print("PASS 7 correlated reveal laws and 40 dyadic rank budgets")
