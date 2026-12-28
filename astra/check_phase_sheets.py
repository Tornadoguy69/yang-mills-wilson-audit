"""Exact checks for the integer phase cover, frequency encoding and pivots."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def sylvester(n):
    return [[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(n)]


def mul(a, v):
    return tuple(sum(x*y for x, y in zip(row, v)) for row in a)


def norm1(x):
    return sum(map(abs, x))


def check(n):
    a = sylvester(n)
    for i, row in enumerate(a):
        assert mul(a, row) == tuple(n*int(i == j) for j in range(n))
    # Compare l1 after truncation without approximating sqrt(n).
    def nearest(t):
        b = isqrt(t*t//n)
        return (b + (4*t*t > n*(2*b+1)**2)) * (1 if t >= 0 else -1)

    count = 0
    for k in product(range(-1, 2), repeat=n):
        if not any(k):
            continue
        y = mul(a, k)
        assert norm1(y) >= n
        z = tuple(isqrt(t*t//n)*(1 if t >= 0 else -1) for t in y)
        u = tuple(t-nearest(v) for t, v in zip(k, mul(a, z)))
        # E/sqrt(n)=sum min(y^2/n, |y|/sqrt(n)).
        # For nonsquare n compare the rational and radical parts by squaring.
        small = sum(Q(t*t, n) for t in y if t*t <= n)
        big = sum(abs(t) for t in y if t*t > n)
        for val in (norm1(z), Q(norm1(u), 2)):
            assert val <= small or (val-small)**2*n <= big**2
        count += 1
    return count


if __name__ == "__main__":
    print("PASS", sum(check(n) for n in (1, 2, 4, 8)), "nonzero phase words")
