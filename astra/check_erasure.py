"""Exact finite tests of the positive splitting and posterior identities."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import isqrt

signs = (-1, 1)
bits = list(product(signs, repeat=2))
def D(x, y):
    # D in log(2) units at beta=log(2) on the central subgroup.
    return 1-x*y

def split(x, s, i, j):
    k = Q(1, 2**(D(x,i)+D(x,j)))
    b = Q(1, 2**(6*D(x,s)+3*(D(s,i)+D(s,j))//2))
    assert 0 < b <= k
    return b, k-b

def root_lower(r):
    scale = 10**25
    return Q(isqrt((r.numerator*scale**2)//r.denominator),scale)

def log_bounds(q):
    """Rigorous log interval with atanh remainder and binary reduction."""
    if q < 1:
        l,h = log_bounds(1/q)
        return -h,-l
    if q > 2:
        k = (q.numerator//q.denominator).bit_length()-1
        a,b = log_bounds(Q(2))
        l,h = log_bounds(q/2**k)
        return l+k*a,h+k*b
    t = (q-1)/(q+1)
    l = 2*sum(t**i/i for i in range(1,32,2))
    return l,l+2*t**33/(33*(1-t*t))

def test(seed):
    # General positive graphical-model factors on x, (x,B), and (B,Y).
    # Spatial factor couples the two candidate sites. F is a retained staple.
    joint = defaultdict(Q)
    ax,ay,a,xy,x,xb = [defaultdict(Q) for _ in range(6)]
    for f,(u,v),(i,j),y,flags in product(signs,bits,bits,signs,product(range(2),repeat=2)):
        X=(f,u,v)
        A=(f,u*flags[0],v*flags[1])
        B=(i,j)
        val = ((3+u*v+f*v)*(seed+4+i*y+2*j*y)
               *split(u,f,i,j)[flags[0]]*split(v,-f,j,i)[flags[1]])
        joint[X,A,B,y]+=val
        ax[A,X]+=val
        ay[A,y]+=val
        a[A]+=val
        xy[X,y]+=val
        x[X]+=val
        xb[X,B]+=val
    Z=sum(x.values())
    small_high=big_low=dist_high=small_low=Q(0)
    for (A,X),v in ax.items():
        for y in signs:
            p = ay[A,y]/a[A]
            q = xy[X,y]/x[X]
            assert sum(joint[X,A,B,y] for B in bits)==v*p
            lo,hi=log_bounds(p/q)
            small_high+=v*p*hi
            small_low+=v*p*lo
            dist_high+=v*(p+q-2*root_lower(p*q))
    for (X,B),v in xb.items():
        for y in signs:
            p=sum(joint[X,A,B,y] for A,U in ax if U==X)/v
            q=xy[X,y]/x[X]
            big_low+=v*p*log_bounds(p/q)[0]
    assert 0<dist_high<small_low<=small_high<big_low
    assert Z==sum(a.values())
    return len(joint)

assert sum(test(s) for s in range(1,7))==1536
# log(4/3) upper bound needed in the simultaneous count.
assert Q(1,2)-Q(3,2)*log_bounds(Q(4,3))[1] > Q(1,16)
print("6 exact coupled models, 1536 split terms, posterior KL and count bounds passed")
