"""Exact nonnegative first-hit law, mixed step count and signs."""
from fractions import Fraction as F
from math import comb

def binom(n,k):
    return comb(n,k) if 0<=k<=n else 0

def p(m,t):
    return F(binom(2*m,m+t),4**m)

def hit(m,t):
    return F(abs(t),m)*p(m,t)

for m in range(1,81):
    for t in range(1,m+2):
        assert hit(m,t)==(p(m-1,t-1)-p(m-1,t+1))/4
    assert 2*sum(t*hit(m,t) for t in range(1,m+1))==F(1,2)

count=0
for s in map(F,(0,1,4,7,11,12)):
    H=1-s/12
    # First hit after h steps by backward recurrence with absorbing boundary.
    prev=[F(1)]+[F(0)]*27
    for h in range(1,26):
        curr=[F(0)]+[((14-s)*prev[t]+prev[t-1]+prev[t+1])/16
                     for t in range(1,27)]+[F(0)]
        for t in range(h+2):
            total=sum(F(comb(h-1,m-1)*3**(h-m),4**h)*hit(m,t)*H**(h-m)
                      for m in range(1,h+1))
            assert total==curr[t]
            count+=1
        prev=curr
k=F(4,7)
assert max(-3*k/4,k-1,-F(1,2))==-F(3,7)
assert -F(3,7)+3*F(1,7)==0
print("80 reflection laws,",count,"mixed first-hit entries and exponent checks passed")
