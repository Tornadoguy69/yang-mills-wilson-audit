"""Exact checks for color independence, SU(2) character estimates and last reveal."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def colors(n):
    def shift(x, i):
        return tuple((v+(j == i)) % n for j, v in enumerate(x))

    def color(x, i):
        return i, (sum(x)-x[i]) % 2

    checks = 0
    for x in product(range(n), repeat=3):
        for i in range(3):
            assert color(x, i) == color(shift(x, i), i)
            for j in range(i):
                assert len({color(x, i), color(x, j), color(shift(x, j), i),
                            color(shift(x, i), j)}) == 4
                checks += 1
    return checks


def bessel_bounds(j, x):
    # Series for I_j with an outward geometric bound beyond term k.
    term = (x/2)**j/factorial(j)
    total = term
    for k in range(1, 90):
        term *= x*x/(4*k*(j+k))
        total += term
    ratio = x*x/(4*90*(j+90))
    assert ratio < 1
    return total, total+term*ratio/(1-ratio)


def characters():
    count = 0
    for x in map(F, ["1/32", "1/2", "1", "3", "6", "12", "24", "48"]):
        z = 1/(1+2*x/3)
        # exp(-z) >= sum through odd order 5, 0 < z < 1.
        ez = sum((-z)**k/factorial(k) for k in range(6))
        for j in range(1, 25):
            a, b = bessel_bounds(j, x)
            c, d = bessel_bounds(j+1, x)
            assert 0 < c <= d < ez*a
            count += 1
    return count


def last_reveal(n):
    # Nonempty proper occupied edge sets must have a degree-one site.
    for bits in product((0, 1), repeat=n):
        if 0 < sum(bits) < n:
            assert any(bits[i-1]+bits[i] == 1 for i in range(n))
    # On the 0,2 holonomy labels the adjoint multiplication block is
    # [[0,1],[1,1]]. Higher labels cancel from the commutator [B,B].
    for u, c in product((F(1, 7), F(1, 2), F(4, 5)), repeat=2):
        r = u**n * F(1, 3**(n-1))
        K00, K02, K22 = 1, r*c, (1+r)*c*c
        X00, X02, X22 = 0, r*c/u, r*c*c/u
        comm = K00*X02+K02*X22-X00*K02-X02*K22
        assert comm == r*c*(1-c*c)/u > 0
    return 2**n-2


if __name__ == "__main__":
    print(sum(colors(n) for n in (4, 8, 12, 16)), "periodic plaquette color checks")
    print(characters(), "rigorously bracketed Bessel quotients")
    print(sum(last_reveal(n) for n in (4, 6, 8, 10, 12)), "proper cycle subsets")
    for l in range(120):
        assert sum((-1)**j * c * (l+1-j)**2
                   for j, c in enumerate((1, 3, 3, 1)) if j <= l) == int(l < 2)
    print("120 Fourier series coefficients passed")
