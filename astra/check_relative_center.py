"""Exact eight-way orbit loss and equal-gap symmetrization."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def inner(a, b):
    return Q(sum(x*y for x, y in zip(a, b)), len(a))


def test(K, M):
    one = [1]*8
    Z, D = inner(K, K), inner(M, M)
    u, v = inner(K, one), inner(M, one)
    rho, s = 1-u*u/Z, 1-v*v/D
    assert 0 <= rho <= Q(7, 8)
    proj = inner(K, M)/Z
    err = [y-proj*x for x, y in zip(K, M)]
    assert inner(err, K) == 0
    assert inner(err, err) == D-Z*proj**2
    assert (inner(K, M)-u*v)**2 <= Z*D*rho*s
    l1 = inner(K, list(map(abs, M)))
    assert 0 <= l1-abs(inner(K, M))
    assert (l1-abs(inner(K, M)))**2 <= 4*s*D*Z


def gap():
    for x, y, l in product(range(5), range(5), range(2, 9)):
        for d in range(1, l):
            assert x**d*y**(2*l-d)+x**(2*l-d)*y**d >= 2*(x*y)**l


if __name__ == "__main__":
    rng = Random(792)
    for _ in range(400):
        test([rng.randint(1, 20) for i in range(8)],
             [rng.randint(-20, 20) for i in range(8)])
    gap()
    print("PASS 400 relative-center orbits and 700 symmetric gap checks")
