"""Exact noncommuting time-block projections and period normalization tests."""
from fractions import Fraction as F

def mm(*mats):
    a=mats[0]
    for b in mats[1:]:
        a=[[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
    return a

def trace(a):
    return sum(a[i][i] for i in range(len(a)))

def diag(*d):
    return [[x if i==j else F(0) for j in range(len(d))] for i,x in enumerate(d)]

def diff(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]

def power(a,n):
    ret=diag(*([F(1)]*len(a)))
    while n:
        if n%2:
            ret=mm(ret,a)
        a=mm(a,a)
        n//=2
    return ret

count=0
for r in range(1,8):
    f=[F(100),F(r),F(1)]
    Zf=sum(x*x for x in f)
    R=[[x*y/Zf for x in f] for y in f]
    I=diag(F(1),F(1),F(1))
    U=diag(F(1),F(3,5),F(1,2))
    for pi in (R,diff(I,R)):
        Q=mm(pi,U,pi)
        assert mm(Q,U)!=mm(U,Q)
        for P in (12,24,36,48):
            Z=trace(power(U,P))
            rho=trace(mm(diff(I,pi),power(U,P)))/Z
            assert 0<=1-trace(power(Q,P))/Z<=P*rho
            for p in (2,4,6,12):
                n=P//p
                Qn=power(Q,n)
                assert trace(mm(power(U,P-n),Qn))>=(1-2*n*rho)*Z
                assert trace(power(diff(power(U,n),Qn),p))<=2**p*Z*min(1,P*rho)
                count+=1
print(count,"noncommuting powers and 56 partition bounds passed")
for P in range(24,125,4):
    for b in range(1,4):
        d=b+2
        t=P//2-2*d-2
        for u in range(2*b,P//2-6):
            w=u-b
            v=P//2-w
            assert w+2==u+2-b and v+t==P-u-6-b
            assert w+v+2*(d+1+t//2)==P
            assert t>=1 and min(w,v)>0
print("common asymmetric padding lengths passed")
