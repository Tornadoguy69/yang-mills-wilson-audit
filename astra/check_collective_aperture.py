"""Exact finite checks of the gap accounting, skew weights and row moments."""
from fractions import Fraction as F
from math import factorial


def gaps():
    n = 0
    for N in range(31, 100):
        for ell in (2, 4, 6):
            L = ell+3
            for p in range(2, N, 2):
                if not N < L*p or not ell*p < N:
                    continue
                delta = F(N, p)-ell
                assert p*delta == N-p*ell
                m = N//L
                spacings = [L]*(m-1)+[N-(m-1)*L]
                assert sum(F(1, p)+(s-ell-delta)/N for s in spacings) == 1
                assert min(spacings) > ell+delta
                n += 1
    return n


def pairs():
    n = 0
    for N in (23, 32, 41):
        ell, L = 2, 5
        points = list(range(0, N-L+1, L))
        for r in [F(j, 9) for j in range(1, 10)]:
            A = [(-1)**i*(i+1) for i in range(len(points))]
            total = 0
            for i, a in enumerate(points):
                for j, b in enumerate(points):
                    d = (b-a) % N
                    if not d:
                        continue
                    pair = r**(d-ell)+r**(N-d-ell)
                    assert pair == r**(L-ell)*(r**(d-L)+r**(N-d-L))
                    total -= A[i]*A[j]*pair
            assert total <= 6*r**(L-ell)*sum(a*a for a in A)
            assert r**(L-ell) <= r**(L-ell)+r**(N-L-ell)
            n += 1
    return n


if __name__ == "__main__":
    for k in range(2, 101):
        theta = F(1, k-1)
        assert theta/2+(1-theta)/(2*k) == F(1, k)
        assert factorial(k) <= k**k
    print("PASS", gaps(), "gap allocations,", pairs(), "skew arrays, 99 moments")
