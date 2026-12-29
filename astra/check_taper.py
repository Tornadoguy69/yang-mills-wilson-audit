"""Exact algebraic checks of the covariant shift and symmetric taper."""
from fractions import Fraction as F
from random import Random


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(x):
    a, b, c, d = x
    return a, -b, -c, -d


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(*values):
    return tuple(map(sum, zip(*values)))


def scale(t, x):
    return tuple(t*a for a in x)


def diff(x, y):
    return add(x, scale(-1, y))


def unit(rng):
    x = [rng.randint(-3, 3) for _ in range(3)]
    s = dot(x, x)
    return scale(F(1, 1+s), (1-s, *(2*a for a in x)))


def translated(u, p, q, j):
    n = len(u)
    v = u
    for _ in range(abs(j)):
        if j > 0:
            v = [mul(mul(p[i], v[(i+1) % n]), conj(q[i])) for i in range(n)]
        else:
            v = [mul(mul(conj(p[i-1]), v[i-1]), q[i-1]) for i in range(n)]
    return v


def norm(x):
    return dot(x, x)


def check(n, rng):
    p, q, r, u, v = [[unit(rng) for _ in range(n)] for _ in range(5)]
    uv = list(map(mul, u, v))
    c = {-2: F(1, 4), -1: -1, 1: 1, 2: F(-1, 4)}
    shifts = {}
    for j in c:
        x = translated(u, p, q, j)
        y = translated(v, q, r, j)
        z = translated(uv, p, r, j)
        assert list(map(mul, x, y)) == z
        assert translated(x, p, q, -j) == u
        shifts[j] = x, y, z
    div = 0
    skew = 0
    for i in range(n):
        a, b, ab = [add(*(scale(c[j], shifts[j][s][i]) for j in c)) for s in range(3)]
        div -= 3*dot(u[i], a)
        radial = -sum(c[j]*norm(diff(shifts[j][0][i], u[i])) for j in c)/2
        assert radial == dot(u[i], a)
        rem = add(*(scale(c[j], mul(diff(shifts[j][0][i], u[i]),
                                    diff(shifts[j][1][i], v[i]))) for j in c))
        assert ab == add(mul(a, v[i]), mul(u[i], b), rem)
        lhs = mul(u[i], q[i])
        rhs = mul(p[i], u[(i+1) % n])
        assert norm(diff(lhs, rhs)) == norm(diff(u[i], shifts[1][0][i]))
        s, delta = F(3, 4), F(-1, 5)
        g = mul(u[i], b)
        assert add(scale(s, mul(a, v[i])), scale(s+delta, g)) == add(
            scale(s, diff(ab, rem)), scale(delta, g))
        assert sum(norm(add(uv[i], scale(t*delta, g))) for t in (-1, 1)) == (
            2*norm(uv[i])+2*delta**2*norm(g))
        skew += dot(ab, uv[i])
    assert div == skew == 0


if __name__ == "__main__":
    rng = Random(319)
    for n in range(5, 12):
        for _ in range(4):
            check(n, rng)
    print("PASS 224 twisted periodic sites, quaternion transport, skew, radial and taper signs")
