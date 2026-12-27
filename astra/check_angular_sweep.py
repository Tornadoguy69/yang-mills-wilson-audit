"""Pure rational checks of CutSweep and AngularSweep. Toy laws only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

n = 6
states = list(product((-1, 1), repeat=n))
weights = {x: 20+sum(x[i-1]*x[i] for i in range(n)) for x in states}
mu = {x: F(a, sum(weights.values())) for x, a in weights.items()}
w = {x: F(990+sum(x[i-1]*x[i] for i in range(n)), 1000) for x in states}
h = {x: x[0]+x[1]*x[2]*x[4]+F(x[4], 2) for x in states}
hp = {x: h[x]+F(x[5], 100) for x in states}
one = {x: F(1) for x in states}


def mul(a, b):
    return {x: a[x]*b[x] for x in states}


def sub(a, b):
    return {x: a[x]-b[x] for x in states}


def dot(a, b):
    return sum(mu[x]*a[x]*b[x] for x in states)


def cond(y, s, j):
    def key(x):
        return (x[s:]+x[:s])[:j]
    mass, val = defaultdict(F), defaultdict(F)
    for x in states:
        k = key(x)
        mass[k] += mu[x]
        val[k] += mu[x]*y[x]
    return {x: val[key(x)]/mass[key(x)] for x in states}


dh = {}
for s in range(n):
    energy = energy_p = carleson = F(0)
    for j in range(n+1):
        W = cond(w, s, j)
        H = cond(h, s, j)
        G = cond(mul(w, hp), s, j)
        V = sub(G, H)
        B = {x: G[x]/W[x] for x in states}
        if j:
            d, dp, dw = sub(H, oldH), sub(B, oldB), sub(W, oldW)
            lhs = mul(W, sub(dp, d))
            rhs = sub(sub(sub(V, oldV), mul(sub(W, one), d)), mul(dw, oldB))
            assert lhs == rhs
            dh[s, (s+j-1) % n] = d
            energy += dot(d, d)
            energy_p += dot(dp, mul(w, dp))
            carleson += dot(mul(dw, oldB), mul(dw, oldB))
        oldW, oldH, oldB, oldV = W, H, B, V
    assert energy == dot(h, h) and energy_p == dot(hp, mul(w, hp))
    c = min(w.values())
    assert carleson <= 4*(1-c)**2/c*energy_p

count = 0
for width in range(1, n):
    for first in range(n):
        J = [(first+i) % n for i in range(width)]
        v = [{x: sum(dh[s, j][x] for j in J) for x in states} for s in range(n)]
        for k in range(1, n//width):
            shift = k*width
            for s in range(n):
                u = {x: v[(s-shift) % n][x[shift:]+x[:shift]] for x in states}
                assert dot(v[s], u) == 0
                count += 1
print(n, "martingale laws and", count, "shifted component orthogonalities passed")
