"""Enumerate the signed two-arm cancellation and check critical powers exactly."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def projection(weights, f, indices):
    mass, s = defaultdict(F), defaultdict(F)
    key = {x: tuple(x[i] for i in indices) for x in weights}
    for x, w in weights.items():
        mass[key[x]] += w
        s[key[x]] += w*f[x]
    means = {a: s[a]/m for a, m in mass.items()}
    return {x: means[key[x]] for x in weights}


def replay(j, l, rho):
    weights = {}
    for row in product((-1, 1), repeat=9):
        x, r, d, e, p, q, u, v, c = row
        w = (1+j*x*d)*(1+l*d*r)*(1+j*x*e)*(1+l*e*r)
        w *= (1+rho*r*p)*(1+rho*p*q)*(1+rho*r*u)*(1+rho*u*v)
        assert w > 0
        weights[row] = w
    total = sum(weights.values())
    prob = {x: w/total for x, w in weights.items()}

    def inner(a, b):
        return sum(prob[z]*a[z]*b[z] for z in prob)

    f = {x: x[5]-x[4] for x in prob}
    b = {x: -x[0] for x in prob}
    h = projection(prob, f, [0, 1])
    k = projection(prob, f, [8])
    m = projection(prob, b, [2, 3])
    W = {x: b[x]-m[x] for x in prob}
    assert all(h[x] == (rho*rho-rho)*x[1] and k[x] == 0 for x in prob)
    assert m == projection(prob, b, range(1, 9))
    assert inner(h, h) == (rho*rho-rho)**2 > 0
    assert inner(f, b) == rho*(1-rho)*2*j*l/(1+(j*l)**2) > 0
    assert inner(f, b) == inner(projection(prob, h, [2, 3]), m)
    assert inner(h, W) == inner(f, W) == 0
    assert 0 < inner(W, W) <= 1


if __name__ == "__main__":
    for args in product((F(1, 3), F(4, 5)), repeat=3):
        replay(*args)
    for n in range(1, 100):
        assert n**6*F(1, n**3)**2 == 1
        assert F(n**2, n**5) == F(1, n**3)
    print("PASS 8 positive 512-state laws and 99 cubic scalings")
