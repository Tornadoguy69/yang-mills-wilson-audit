"""Rational transfer and count checks. No sampling or spectral estimate."""
from fractions import Fraction as Q
from itertools import product


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def power(a, n):
    m = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        m = mul(m, a)
    return m


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def verify():
    cases = 0
    for k in ([[5, 3, 2], [3, 4, 1], [2, 1, 3]], [[1]*3 for _ in range(3)]):
        for i, j, l in product((-1, 0, 1), repeat=3):
            a, b, c = k[0][1]*i, k[0][2]*j, k[1][2]*l
            s = [[0, a, b], [-a, 0, c], [-b, -c, 0]]
            for p in (2, 4, 6, 10):
                norm = tr(power(k, p))
                ring, bound = power(k, 0), 1
                for r in range(p):
                    z = Q(2*r+1-p, p)
                    m = [[x+z*y for x, y in zip(row, skew)] for row, skew in zip(k, s)]
                    square = mul(list(zip(*m)), m)
                    assert tr(power(square, p//2)) <= norm*(1+4*z*z)**(p//2)
                    ring = mul(ring, m)
                    bound *= 1+4*z*z
                    cases += 1
                assert 0 <= tr(ring) and tr(ring)**2 <= norm**2*bound
    for d, target in [(3, Q(9, 4)), (4, Q(1, 2))]:
        b = 6-d
        values = []
        for r in [0, Q(b, 2), Q(d)]:
            u = b if not r else min(b, b*b/(2*r))
            values.append(u-Q(d-r, 2))
        assert max(values) == target
    assert 1-Q(9, 4)*Q(11, 27) > 0
    print("PASS", cases, "skew transfer checks, both dense-hole exponents")


if __name__ == "__main__":
    verify()
