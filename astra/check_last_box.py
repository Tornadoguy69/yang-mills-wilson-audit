"""Exact parity transfer and overlapping last-box martingale checks."""
from fractions import Fraction as F
from itertools import product
from math import prod


def parity(n, q=F(3, 4)):
    d = 2**n
    sign = list(map(prod, product((-1, 1), repeat=n)))
    i, b, j = 2, 1, 3
    H = i+b+j
    A, B = ((1-q**b)*q**k for k in (i, j))
    s = q**H

    def K(t, x, y):
        return q**t*(x == y)+(1-q**t)/d

    def M(x, y):
        return (B*sign[y]-A*sign[x])/d

    Z = sum(K(H, x, y)**2 for x in range(d) for y in range(d))
    assert Z == 1+(d-1)*s*s
    signal = sum(M(x, y)**2 for x in range(d) for y in range(d))/Z
    assert signal == (A*A+B*B)/Z
    if n <= 3:
        for x, y in product(range(d), repeat=2):
            assert M(x, y) == sum(
                K(i, x, a)*K(b, a, c)*(sign[c]-sign[a])*K(j, c, y)
                for a, c in product(range(d), repeat=2))
    for y in range(d):
        coeff = sum(sign[x]*M(x, y)/K(H, x, y) for x in range(d))/d
        assert coeff == -A/(1-s)+(A-B)*(1/(1-s)-1/(1+(d-1)*s))/d
        assert -coeff >= A*(1-F(1, d))
        assert coeff**2*(1-q)**2/Z/signal >= (1-F(1, d))**2*(1-q)**2/2


def overlap(n, p):
    def w(bits, j):
        return (bits[j]-p)*(2*prod(bits[:j])-1)
    gram = [[0]*n for _ in range(n)]
    for bits in product((0, 1), repeat=n):
        weight = p**sum(bits)*(1-p)**(n-sum(bits))
        values = [w(bits, i) for i in range(n)]
        for i, j in product(range(n), repeat=2):
            gram[i][j] += weight*values[i]*values[j]
    for i, j in product(range(n), repeat=2):
        assert gram[i][j] == p*(1-p)*(i == j)


if __name__ == "__main__":
    for n in range(1, 7):
        parity(n)
    for n, p in product(range(2, 9), (F(1, 7), F(1, 2), F(3, 4))):
        overlap(n, p)
    print("PASS 6 periodic parity transfers and 21 overlapping reveal Grams")
