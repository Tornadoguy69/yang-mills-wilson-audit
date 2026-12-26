"""Exact fixed-mask tests. No floating-point logarithms or plaquette simulation."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod, isqrt

def root_upper(x):
    s=10**8
    u=isqrt((x.numerator*s*s)//x.denominator)
    return F(u if u*u==x*s*s else u+1,s)

count=0
for i,j,k in product(range(17),range(9),range(-8,9)):
    R,t,c=F(i,4),F(j,4),F(k,8)
    u=root_upper(R*R+t*t+2*R*t*c)
    w=root_upper(9*R*R+t*t-6*R*t*c)
    assert 19*u+10*w<=39*R+58
    count+=1

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
units=[tuple(F(sign*(k==i)) for k in range(4)) for i in range(4) for sign in (-1,1)]
for x,y,z,w in product(units,repeat=4):
    a,b=add(x,y),add(z,w)
    V=add(a,b)
    chords=sum(2-2*dot(r,s) for r in (x,y) for s in (z,w))
    assert chords==8-2*dot(a,b)
    assert chords>=8-dot(V,V)/2

cases=0
for M in range(1,8):
    q=[F(i+2,M+4) for i in range(M)]
    r=[F(i+3,M+6) for i in range(M)]
    H=[b*b/a+(1-b)**2/(1-a) for a,b in zip(q,r)]
    C=max(H)
    for k in range(M+1):
        masks=list(combinations(range(M),k))
        prob=second=0
        for bits in product((0,1),repeat=M):
            p=prod(a if b else 1-a for a,b in zip(q,bits))
            ratios=[y/x if b else (1-y)/(1-x) for x,y,b in zip(q,r,bits)]
            J=sum((prod((ratios[i] for i in s),start=F(1)) for s in masks),F(0))/len(masks)
            prob+=p*J
            second+=p*J*J
        overlap=sum(prod((H[i] for i in set(s)&set(t)),start=F(1))
                    for s,t in product(masks,repeat=2))/len(masks)**2
        hyp=sum(F(comb(k,j)**2,comb(M,j))*(C-1)**j for j in range(k+1))
        assert prob==1 and second==overlap
        assert overlap<=hyp<=(1+(C-1)*F(k,M))**k
        cases+=1
print(count,"exponent bounds, 4096 staple quadruples,",cases,"mixture identities passed")
