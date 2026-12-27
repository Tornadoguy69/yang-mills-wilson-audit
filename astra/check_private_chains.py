"""Exact private-chain accounting. Q8 checks the gauge fibers, not the Wilson law."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import reduce


def mul(x, y):
    # Signed basis indices 1, i, j, k.
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    return (1 if x*y > 0 else -1)*table[abs(x)-1][abs(y)-1]


def inv(x):
    return x if abs(x) == 1 else -x


def check_chain(path):
    # Endpoint gauges are the identity. Internal gauges are partial products.
    gauges = [1]
    for u in path[:-1]:
        gauges.append(mul(gauges[-1], u))
    gauges.append(1)
    new = [mul(mul(gauges[j], u), inv(gauges[j+1])) for j, u in enumerate(path)]
    hol = reduce(mul, path, 1)
    assert new == [1]*(len(path)-1)+[hol]
    return hol


group = [-4, -3, -2, -1, 1, 2, 3, 4]
for x, y, z in product(group, repeat=3):
    assert mul(mul(x, y), z) == mul(x, mul(y, z))
for length in range(1, 6):
    counts = Counter(check_chain(p) for p in product(group, repeat=length))
    assert counts == Counter({g: 8**(length-1) for g in group})

# q <= N^-10. Compare (1+x)^M-1 to Mx/(1-Mx) by positive series.
for n in range(4, 1025, 4):
    q = F(1, n**10)
    x = (1+q)/(1-q)**3 - 1
    assert 0 < x <= 5*q
    t = 6*n**3*x
    eta_cap = t/(1-t)
    assert 0 < eta_cap <= F(31, n**7) < F(1, 2)
    # Remove subpower contact factors. Remaining exponent after all N^3 gains.
    assert eta_cap**2/(1-eta_cap)*n**8*n**3 <= F(1922, n**3)
print("37448 chain gauge fixings and 256 rational damping bounds passed")
