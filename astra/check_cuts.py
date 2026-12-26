"""Exact tests of simplex coefficients and positive seam inequalities. Python 3."""
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import factorial, prod

def dot(i,j):
    return (1 if i*j>0 else -1)*(Q(1) if abs(i)==abs(j) else Q(-1,4))

points = [*range(1,6), *range(-5,0)]
for i,j in product(points,repeat=2):
    w = [Q(4,5)*(1+dot(i,k))*(1+dot(j,k)) for k in range(1,6)]
    assert min(w)>=0 and sum(w)==4+dot(i,j)
    for d in range(6):
        coeff = sum(prod(w[k] for k in r) / Q(prod(factorial(r.count(l)) for l in range(5)))
                    for r in combinations_with_replacement(range(5),d))
        assert coeff == (4+dot(i,j))**d/factorial(d)
print("600 simplex coefficients passed")

def mm(a,b):
    return [[sum(i*j for i,j in zip(r,c)) for c in zip(*b)] for r in a]
def tr(a):
    return sum(r[i] for i,r in enumerate(a))
def power(a,n):
    p = [[int(i==j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        p=mm(p,a)
    return p
def ts(a):
    return list(zip(*a))
def cyc(a,n):
    return tr(power(a,n))

for x,y,z,w in product(range(1,5),repeat=4):
    b=[[x,y,z],[y,x,w]]
    c=[r[:2] for r in b]
    t=mm(b,ts(b))
    td=mm(c,ts(c))
    g=min(Q(a,b) for r,s in zip(td,t) for a,b in zip(r,s))
    for l in range(1,5):
        L=mm(ts(c),mm(power(t,l-1),c))
        for j in [2,4]:
            assert g**j * cyc(t,j*l) <= cyc(L,j) <= cyc(t,j*l)
        ratio=Q(cyc(L,4)*cyc(t,2*l)**2,cyc(t,4*l)*cyc(L,2)**2)
        assert g**4 <= ratio <= 1/g**4
        for k in (1,3):
            u=mm(power(t,k//2),c)
            v=mm(ts(u),mm(power(t,l),u))
            assert g**2 * cyc(t,2*(l+k)) <= cyc(v,2) <= cyc(t,2*(l+k))
print("1024 seam bounds and 2048 retained feature bounds passed")
