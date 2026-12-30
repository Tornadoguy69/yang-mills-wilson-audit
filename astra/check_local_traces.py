"""Exact signed words, quaternion frame identities and precision powers."""
from fractions import Fraction as F
from itertools import permutations, product


def inv(a):
    return tuple(-x for x in a[::-1])


def reduce_word(a, cyclic=False):
    b = []
    for i in a:
        if b and b[-1] == -i:
            b.pop()
        else:
            b.append(i)
    while cyclic and b and b[0] == -b[-1]:
        b = b[1:-1]
    return tuple(b)


def p(i, j):
    return i, j, -i, -j


def outer_edges(word):
    x = [0, 0, 0]
    ans = set()
    for a in word:
        old = tuple(x)
        x[abs(a)-1] += 1 if a > 0 else -1
        if any(old) and any(x):
            ans.add(tuple(sorted((old, tuple(x)))))
    return ans


def words(i, j, k):
    a, b, c, d, e = p(i, j), p(j, k), p(k, i), p(-i, j), p(k, -i)
    assert len(set.union(*(outer_edges(w) for w in (a, b, c, d, e)))) == 10
    for u, v, w in ((a, b, c), (d, b, e)):
        for z in (u+v, v+w, w+u, u+v+w, d+inv(a), inv(e)+c):
            assert len(reduce_word(z, True)) == 6
    for terminal, start in ((d, a), (e, c)):
        assert reduce_word((i,)+terminal+(-i,)) == inv(start)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def mul(a, b):
    u, v = a[1:], b[1:]
    return (a[0]*b[0]-dot(u, v),) + tuple(
        a[0]*y+b[0]*x+z for x, y, z in zip(u, v, cross(u, v)))


def rotate(q, a):
    return mul(mul(q, a), (q[0],)+tuple(-x for x in q[1:]))


def unit(a):
    r = dot(a, a)
    return (F(1-r, 1+r),)+tuple(F(2*x, 1+r) for x in a)


def check(q, a, b, c):
    x, y, z = a[1:], b[1:], c[1:]
    assert dot(a, a) == 1
    assert dot(x, cross(y, z)) == (
        a[0]*b[0]*c[0]-a[0]*dot(y, z)-b[0]*dot(z, x)-c[0]*dot(x, y)
        -mul(mul(a, b), c)[0])
    assert rotate(q, mul(a, b)) == mul(rotate(q, a), rotate(q, b))
    assert dot(x, rotate(q, b)[1:]) == a[0]*b[0]-mul(a, rotate(q, b))[0]
    n = (0, 0, 1)
    u = (F(3, 5), 0, 0, F(4, 5))
    assert dot(x, rotate(u, b)[1:])-x[2]*y[2] == (
        F(-7, 25)*(dot(x, y)-x[2]*y[2])+F(24, 25)*dot(x, cross(n, y)))


if __name__ == "__main__":
    for perm, signs in product(permutations((1, 2, 3)), product((-1, 1), repeat=3)):
        words(*(x*y for x, y in zip(perm, signs)))
    samples = list(map(unit, ((1, 2, 3), (2, -1, 1), (0, 2, 1), (3, 1, -1))))
    for args in product(samples, repeat=4):
        check(*args)
    assert -45 < -3*14
    assert 8+2*(3-45+2*14) == -20
    assert 8+3-14 == -3
    print("PASS 48 signed path systems, 256 quaternion tuples, precision powers")
