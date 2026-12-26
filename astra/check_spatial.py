"""Rational tests of the row-selection identities. Uses integer unnormalized rows."""
from fractions import Fraction as Q
from itertools import product
def mm(a,b):
    return [[sum(i*j for i,j in zip(row,col)) for col in zip(*b)] for row in a]

def ts(a):
    return list(zip(*a))

def tr(a):
    return sum(row[i] for i,row in enumerate(a))

def sq(a):
    return sum(x*x for x in a)

def residual(rows):
    return sum(sq(x) for x in rows)

def remove(rows, v):
    return [[x-Q(sum(t*u for t,u in zip(row,v)),sq(v))*y
             for x,y in zip(row,v)] for row in rows]

def check(rows,Z,S2):
    left = residual(rows)
    e = Q(left,Z)
    if not left:
        return
    probs,losses=[],[]
    for row in rows:
        if sq(row):
            probs.append(Q(sq(row),left))
            losses.append(e-Q(residual(remove(rows,row)),Z))
    D=mm(ts(rows),rows)
    gain=sum(p*d for p,d in zip(probs,losses))
    assert sum(probs)==1
    assert gain==Q(tr(mm(D,D)),Z**2)/e
    assert gain*S2>=e**2

for a,b,c,d in product(range(1,5),repeat=4):
    f=[[a,b],[b,c],[d,a]]
    k=mm(f,ts(f))
    Z=residual(k)
    S2=Q(tr(k)**2,Z)
    check(k,Z,S2)
    for row in k:
        rows=remove(k,row)
        gram_tail=1-sum(Q(sum(x*y for x,y in zip(r,row))**2,Z*sq(row)) for r in k)
        assert gram_tail==Q(residual(rows),Z)
        check(rows,Z,S2)
print("256 cut laws, 768 first-row choices and second-step conditional gains passed")
