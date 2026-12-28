"""Rational replay for dense-gradient signs, mixed moments and weighted jumps."""
from fractions import Fraction as F
from math import comb
from itertools import product
from collections import Counter


def add(p, q):
    return [a+b for a, b in zip(p+[0]*len(q), q+[0]*len(p))][:max(len(p), len(q))]


def mul(p, q):
    v = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            v[i+j] += a*b
    return v


def diff(p):
    return [j*a for j, a in enumerate(p)][1:] or [0]


def lap(p):
    return add(mul([1, 0, -1], diff(diff(p))), mul([0, -3], diff(p)))


def haar(p):
    return sum(F(a*comb(2*j, j), (j+1)*4**j) for j, a in enumerate(p[::2]))


def gradients():
    for k, b in product(range(1, 19), range(1, 13)):
        p = [b+2, -1, b]
        g = [2, -b]+[0]*k+[1]
        lhs = haar(mul(p, mul([1, 0, -1], mul(diff(g), diff(g)))))
        a = haar(mul(g, lap(mul(p, g))))
        c = haar(mul(mul(g, g), lap(p)))
        assert lhs > 0 and lhs == -a+c/2
        assert haar(lap(g)) == 0
    for m in range(1, 5):
        for k in range(1, 3):
            count = sum(1 for word in product(range(m), repeat=4*k)
                        if min(Counter(word).values()) >= 2)
            assert count <= (4*k)**(4*k)*m**(2*k)


def face_set(n, start):
    faces = set()

    def shift(x, j, a):
        return tuple((v+a*(i == j)) % n for i, v in enumerate(x))

    def face(x, i, j):
        return (x, min(i, j), max(i, j))

    x = (start, 0, 0, 0)
    for s in (-1, 1):
        y = shift(x, 0, s)
        base = x if s > 0 else y
        local = {face(base, 0, 1)}
        for j in (2, 3):
            for r in (-1, 1):
                b = x if r > 0 else shift(x, j, -1)
                faces.add(face(b, 1, j))
                w = b if s > 0 else shift(b, 0, -1)
                local.update([face(shift(b, 0, s), 1, j), face(w, 0, j),
                              face(shift(w, 1, 1), 0, j), face(shift(base, j, r), 0, 1)])
        assert len(local) == 17
        faces.update(local)
    assert len(faces) == 38
    return faces


if __name__ == "__main__":
    gradients()
    for n in range(4, 129, 4):
        all_faces = set().union(*(face_set(n, t) for t in range(0, n, 4)))
        assert len(all_faces) == 38*(n//4)
    z = F("0.18")
    assert max(4*z-8*z*z, F(1, 2)-2*z**3) < F("0.49")
    extra = (6-4*F("0.49"))/2
    assert F(".999")*(8+extra) - 8 - F("2.008") == F(".00198")
    slope_cap = 11/(3*F("3.14")**2)
    assert 4*slope_cap < F(3, 2)
    assert (8+2*F(".001")+2*F(".001"))*slope_cap < F("2.98")
    print("216 Haar gradient identities, 8 moment counts, 32 periodic face packings and rational margins passed")
