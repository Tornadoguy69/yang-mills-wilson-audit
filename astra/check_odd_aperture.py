"""Exact checks of inverse kernels, optimization, mixed moments and reflection signs."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def inverse_kernel(r):
    a = r/(1-r)**2
    c = (1-r)/(1+r)
    assert c*c*(1+4*a) == 1

    def k(n):
        return c*r**abs(n)
    for n in range(-14, 15):
        assert (1+2*a)*k(n)-a*(k(n+1)+k(n-1)) == (n == 0)
    for n in range(8):
        assert sum(k(i) for i in range(-n, n+1)) + 2*k(n+1)/(1-r) == 1


def minimum(x):
    opt = max(0, 1/x-Q(1, 2))
    val = (1+x*opt)**2/(1+4*opt)
    assert val == (x*(1-x/4) if x < 2 else 1)
    for i in range(51):
        a = Q(i, 7)
        if x < 2:
            assert (1+a*x)**2-val*(1+4*a) == x*x*(a-opt)**2
        assert val <= (1+a*x)**2/(1+4*a)


def bridge():
    for n in range(1, 9):
        w = [Q(comb(n, i), 2**n) for i in range(n+1)]
        f = [Q(2*i-n+1, n+2) for i in range(n+1)]
        assert sum(w) == 1
        assert sum(-a*b*u*v for a, u in zip(w, f) for b, v in zip(w, f)) == \
            -sum(a*u for a, u in zip(w, f))**2


def gaussian(k):
    m = 1
    for j in range(k):
        m *= 2*j+1
    return m


def shell():
    for i, j in product(range(2), repeat=2):
        assert gaussian(i+1) == (1+2*i)*gaussian(i)
        assert Q(gaussian(i+1)*gaussian(j+1), gaussian(i)*gaussian(j)) <= 9
    for a, b, x, y in product(map(Q, (0, 1, 3)), repeat=4):
        assert (1+2*a*(1-x))*(1+2*b*(1-y)) == (
            (1+2*a)*(1+2*b)-2*a*(1+2*b)*x-2*b*(1+2*a)*y+4*a*b*x*y)


if __name__ == "__main__":
    for i in range(30):
        inverse_kernel(Q(i, 30))
    for i in range(1, 81):
        minimum(Q(i, 20))
    bridge()
    shell()
    print("PASS 30 inverse kernels, 80 minima, 8 mirror laws and shear moment checks")
