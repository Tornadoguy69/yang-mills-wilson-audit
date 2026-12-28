"""Exact arithmetic for the outward innovation and spatial witness."""
from fractions import Fraction as Q
from itertools import product


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def power(a, n):
    b = [[int(i == j) for i in range(len(a))] for j in range(len(a))]
    for _ in range(n):
        b = mul(b, a)
    return b


def sub(a, b):
    return [[x-y for x, y in zip(r, s)] for r, s in zip(a, b)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def test(T, H, d):
    n = len(T)
    ids = range(n)
    xmark = [[(i+1)*(j+1) for j in ids] for i in ids]
    m = mul(mul(T, sub(mul(T, xmark), mul(xmark, T))), power(T, H-2))
    near = power(T, H)
    short = power(T, d)
    outer = power(T, H-2*d)
    long = power(T, H+2*d)
    N = mul(mul(short, m), short)
    Z = sum(dot(row, row) for row in near)
    F = Q(sum(dot(row, row) for row in m), Z)
    assert F > 0
    k = [[Q(N[i][j], long[i][j]) for j in ids] for i in ids]
    B = mul(mul(short, [[k[i][j]*outer[i][j] for j in ids] for i in ids]), short)
    response = [[Q(0) for _ in ids] for _ in ids]
    loss = cross = far = total = 0
    for x, y, z, w in product(ids, repeat=4):
        p = Q(short[z][x]*near[x][y]*short[y][w]*outer[w][z], Z)
        h = Q(m[x][y], near[x][y])
        delta = h-k[z][w]
        response[x][y] += p*delta
        total += p
        loss += p*delta**2
        cross += p*delta*h
        far += p*k[z][w]**2
    assert total == 1 and 0 < loss == cross == F-far
    for x, y in product(ids, repeat=2):
        assert response[x][y] == (m[x][y]-B[x][y])*near[x][y]/Z
    assert sum(dot(row, row) for row in short) == sum(power(T, 2*d)[i][i] for i in ids)


def vectors():
    a = [(Q(3, 5), Q(4, 5)), (Q(-4, 5), Q(3, 5)), (Q(0), Q(1))]
    b = [(Q(5, 13), Q(-12, 13)), (Q(1), Q(0)), (Q(-1), Q(0))]
    for i, j, k in product(range(1, 5), repeat=3):
        terms = [(dot(x, y), (s+1)*(t+1)*(i+j*s+k*t))
                 for s, x in enumerate(a) for t, y in enumerate(b)]
        assert sum(abs(c)*w for c, w in terms)**2 <= (
            sum(c*c*w for c, w in terms)*sum(w for _, w in terms))
        assert all(-1 <= c <= 1 for c, _ in terms)


if __name__ == "__main__":
    assert sum((i ^ j ^ k ^ l) == 0 for i, j, k, l in product(range(4), repeat=4)) == 64
    cases = 0
    for T, H in product(([[4, 1], [1, 2]], [[5, 2, 1], [2, 6, 1], [1, 1, 3]]),
                        range(4, 14, 2)):
        for d in range(1, H//2):
            test(T, H, d)
            cases += 1
    vectors()
    print("PASS", cases, "nested kernels, 64 vector weights, 64 quaternion monomials")
