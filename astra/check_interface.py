"""Run python -I check_interface.py without -O. Rational checks, no Wilson simulation."""
from fractions import Fraction as Q
from math import factorial
from itertools import product

def bounds(e, sign):
    scale = 10**16
    u, h = e, 0
    for _ in range(4):
        assert 0 < u < 1
        a = sum(u**i / factorial(i) for i in range(1,10))
        if sign == 1:
            a += u**10 / (factorial(10)*(1-u/11))
        y = a*a/2
        assert 0 < y < 1
        b = sum(y**i / i for i in range(1,6))
        if sign == 1:
            b += y**6/(6*(1-y))
        b = Q(-sign*((-sign*b*scale)//1),scale)
        h, u = 2*h+b, 2*u+b
    return b,h

e = Q(22,1000)
dl,hl = bounds(e,-1)
du,hu = bounds(e,1)
assert Q('0.0353399') < hl < hu < Q('0.0353400') < 74*e**2
assert dl < du < 43*e**2
print("M106 D4",dl,du,"H4",hl,hu)
def tr(m):
    return list(zip(*m))

def mul(a,b):
    return [[sum(i*j for i,j in zip(x,y)) for y in tr(b)] for x in a]

def norm(m):
    return sum(i*i for row in m for i in row)

def gram(m):
    return mul(tr(m),m)

def pur(m):
    return Q(norm(gram(m)),norm(m)**2)

def power(a,n):
    out = [[int(i==j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        out = mul(out,a)
    return out

def trace(a):
    return sum(a[i][i] for i in range(len(a)))

def test(k):
    t = mul(k,tr(k))
    for n in range(2,8):
        b = power(t,n//2)
        if n%2:
            b = mul(b,k)
        assert pur(b)==Q(trace(power(t,2*n)),trace(power(t,n))**2)
    g = gram(k)
    A = norm(g)
    # Smallest rational upper bound for the reciprocal two-sided curvature.
    c = max(Q(k[i][j]**2,k[(i+1)%3][j]*k[(i-1)%3][j])
            for i,j in product(range(3),range(2)))
    for s in (-1,1):
        mgf = 0
        for i,y,z in product(range(3),range(2),range(2)):
            a,b = k[i][y],k[i][z]
            u,v = k[(i+s)%3][y],k[(i+s)%3][z]
            w = Q(u*b,a*v)
            mgf += a*b*g[y][z]*w
            assert Q((a*a+u*u)*(b*b+v*v),(a*b+u*v)**2) <= (2+w+1/w)/4
        assert A<=mgf<=c*A
    # Exact angular tangent inequality after squaring (lambda >= 0).
    m = mul(k,g)
    assert norm(m)**2 <= A**3
    for j in range(2):
        assert sum(x[j]**2 for x in k)==g[j][j]

for v in product(range(1,5),repeat=6):
    test([v[:2],v[2:4],v[4:]])
print("4096 rectangular kernels, 24576 purity tests, 8192 moment tests passed")
