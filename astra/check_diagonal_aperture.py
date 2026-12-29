"""Exact torus, reflection and finite Fejer bookkeeping. No thermal assumption tested."""
from fractions import Fraction as F


def reflect(s, a, b):
    return s-b, s-a


def check(N):
    h = N//2
    for s in range(N):
        for a in range(N):
            assert reflect(s, a, s-a) == (a, s-a)
            b = s+h-a
            u, v = reflect(s, a, b)
            assert ((u-a) % N, (v-b) % N) == (h, h)
            assert (u-a, v-b) == (-h, -h)
            i, j = reflect(s, a, b+2*s)
            assert (i, j-2*s) == reflect(-s, a, b)
    # (N,-N) = 2(h,h) - (0,2N) and the closing twist has order 4.
    assert (2*h, 2*h-2*N) == (N, -N)
    assert [i*h % (2*N) for i in range(4)] == [0, h, N, 3*h]
    assert N*N == h*2*N


def fejer(m):
    n = 2*m
    f = {k: F((k+3)**2, 3*n+1) for k in range(1-n, n)}
    f[0] = -1
    rhs = sum((1-F(abs(k), n))*v for k, v in f.items())
    assert sum(f[j-i] for i in range(n) for j in range(n))/n == rhs
    assert sum((f[k]+f[-k])/2 for k in range(1, m+1)) <= rhs+1


if __name__ == "__main__":
    for i in range(2, 33):
        check(4*i)
        fejer(i)
    print("PASS 31 half-period twists, conjugations, rectangle bases and Fejer sums")
