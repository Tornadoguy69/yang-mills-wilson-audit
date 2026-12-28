"""Check the two-reflection bound, a joint obstruction and strip coefficients."""
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac


def check(e):
    # K=I+eJ, X=(pq^T+qp^T)/2. Full square with positive entries.
    p, q = (1, -1, 0, 0), (0, 0, 1, -1)
    labels = range(4)

    def k(i, j):
        return (i == j)+e

    def x(i, j):
        return Q(p[i]*q[j]+p[j]*q[i], 2)

    def f(i, j):
        return x(i, j)/k(i, j)

    Z = 3+(1+4*e)**4
    law = {(c, a, b, r): k(c, b)*k(a, b)*k(c, r)*k(a, r)/Z
           for c, a, b, r in product(labels, repeat=4)}
    assert sum(law.values()) == 1
    H = {}
    for c, a in product(labels, repeat=2):
        row = [(w, f(i, b)) for (i, j, b, r), w in law.items() if (i, j) == (c, a)]
        H[c, a] = sum(w*t for w, t in row)/sum(w for w, t in row)
        assert H[c, a] == x(c, a)/((c == a)+2*e+4*e*e)
    F = sum(w*H[c, a]**2 for (c, a, b, r), w in law.items())
    F4 = sum(w*f(c, b)*f(c, r)*f(a, b)*f(a, r)
             for (c, a, b, r), w in law.items())
    assert F == F4 == 2/Z
    assert sum(w*abs(H[c, a]) for (c, a, b, r), w in law.items()) == 4*(2*e+4*e*e)/Z
    for bits in product((0, 1), repeat=4):
        mass = sq = cross = mean = 0
        for (c, a, b, r), w in law.items():
            m = w*bits[a]
            mass += m
            sq += m*H[c, a]**2
            cross += m*f(c, b)*f(c, r)
            mean += m*H[c, a]
        assert mean == 0 and sq == cross == mass*F and sq**2 <= mass*F4


if __name__ == "__main__":
    for j in (2, 10, 64, 1000):
        check(Q(1, j))
    for k in range(1, 501):
        assert fac(2*k+7)*fac(k) <= 128*fac(k+7)*fac(2*k)
    for n in range(6, 32):
# Test only periods strictly beyond the geometric threshold.
        for d in range(1, (n-1)//3+1):
            for start in range(2*n):
                assert any((start-s) % (2*n)+d <= n
                           for s in (d, -d, n+d, n-d))
    print("PASS 64 event tests, rare joint obstruction, 500 coefficients and arc covers")
