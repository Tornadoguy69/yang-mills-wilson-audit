"""Exact algebra for Wilson score separation. No simulated Wilson rows."""
from fractions import Fraction as F
from itertools import product

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def gram(x,y):
    return dot(x,x)*dot(y,y)-dot(x,y)**2

n=0
for d in product(range(-3,4),repeat=3):
    s=dot(d,d)
    if not s:
        continue
    for u in [(1,0,0),(0,1,0),(0,0,1),(2,3,-1)]:
        # Rephase Fourier coordinates. h/m = (d wedge u)/s.
        z=[ui-di*F(dot(d,u),s) for ui,di in zip(u,d)]
        assert not dot(z,d)
        assert F(gram(d,u),s)==dot(z,z)
        assert dot(z,u)==dot(z,z)
        n+=1
print(n,"score duality identities")
def moments(vals,p):
    return sum(v*w for v,w in zip(vals,p))
m=0
for vals in product(range(1,5),repeat=6):
    a,b=vals[:3],vals[3:]
    p=[F(2,9),F(3,9),F(4,9)]
    num=moments([x*x for x in a],p)*moments([x*x for x in b],p)
    den=moments([x*y for x,y in zip(a,b)],p)
    gap=sum(p[i]*p[j]*(a[i]*b[j]-a[j]*b[i])**2
            for i,j in product(range(3),repeat=2))/2
    assert num-den**2==gap>=0
    assert gap/den<=gap*moments([F(1,x*y) for x,y in zip(a,b)],p)
    m+=1
print(m,"hidden rotation identities and reciprocal bounds")
