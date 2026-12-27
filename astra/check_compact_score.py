"""Exact checks of the compact Wilson score extension."""
from fractions import Fraction as F
from math import comb
from itertools import product

def test(n, s, k):
    # Lazy walk on spatial Fourier modes with rational Laplacian s.
    h=1-s/12
    b0=sum(h**i for i in range(k))/12
    assert s*b0==1-h**k
    b=[b0]+[F(0)]*(n+3)
    for _ in range(n):
        b=[b0]+[((14-s)*b[t]+b[t-1]+b[t+1])/16 for t in range(1,n+3)]+[F(0)]
    residual=[(2+s)*b[t]-b[t-1]-b[t+1] for t in range(1,n+2)]
    assert max(residual)<=0
    if s==0:
        avoid=sum(F(comb(n,m)*7**(n-m),8**n)*F(comb(m,m//2),2**m) for m in range(n+1))
        assert -sum(residual)==b0*avoid
    # Time adjoint and sign on arbitrary signed input, both half-spaces.
    B={t:F((t**3+3*t+7)%13-6) for t in range(-n-2,n+3)}
    lhs=sum(s*b[abs(t)]*B[t] for t in B)
    lhs+=sum((b[abs(t+1)]-b[abs(t)])*(B[t+1]-B[t]) for t in range(-n-2,n+2))
    rhs=((s+2)*b0-2*b[1])*B[0]
    rhs+=sum(r*(B[t]+B[-t]) for t,r in enumerate(residual,1))
    assert lhs==rhs

for n,s,k in product(range(1,25),map(F,(0,1,3,6,10,12)),(1,3,8)):
    test(n,s,min(k,n))
print("432 walk, residual and adjoint cases passed")

# D^*D=sI-dd^*, after Fourier rephasing. Check all temporal curl components.
for d in product(range(-2,3),repeat=3):
    s=sum(x*x for x in d)
    for u in ((1,0,0),(0,-1,0),(0,0,1),(1,-2,3)):
        du=sum(x*y for x,y in zip(d,u))
        for i in range(3):
            assert s*u[i]-d[i]*du==sum(d[j]*(d[j]*u[i]-d[i]*u[j]) for j in range(3))
k,b=F(2,7),F(7)
assert max(-3*k/4,1-b/4,k-F(1,2),k+3-b/2)==-F(3,14)
assert -F(3,14)+3*F(1,14)==0
print("1500 temporal components and rational exponent balance passed")
