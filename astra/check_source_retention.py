"""Same-period arithmetic and connected-box tests. All entries rational."""
from fractions import Fraction as F
from itertools import product

def mm(*args):
    a=args[0]
    for b in args[1:]:
        a=[[sum(i*j for i,j in zip(row,col)) for col in zip(*b)] for row in a]
    return a

def tr(a):
    return a[0][0]+a[1][1]

def diag(x,y):
    return [[x,F(0)],[F(0),y]]

def power(a,k):
    return mm(diag(F(1),F(1)),*([a]*k))

def transpose(a):
    return [list(row) for row in zip(*a)]

def norm2(a):
    return tr(mm(a,transpose(a)))

def diff(a,b):
    return [[x-y for x,y in zip(i,j)] for i,j in zip(a,b)]

count=0
for b,u,P in product(range(1,7),range(1,31),range(24,121,4)):
    if u<b or P<=2*(u+b+8):
        continue
    d,s,L=b+2,u+2-b,P-u-6-b
    r=1
    t=P//2-2*d-r
    x,y=F(s-r,2),F(L-t,2)
    assert min(t,x,y)>0 and x+y==P//4 and s+L+2*d==P
    assert 2*t-1>0 and 4*d+2*r+2*t==P
    count+=1
print(count,"registered arm placements passed")

# P=24, b=1,u=5,d=3,s=6,L=12, r=2,t=4,x=2,y=4.
for i,j in product(range(1,8),range(1,6)):
    def K(t):
        return diag(F(1),F(i,i+1)**t)
    X=[[F(1),F(j)],[F(j),F(-2)]]
    D=diff(mm(K(1),X),mm(X,K(1)))
    assert D[0][1]==-D[1][0] and D[0][0]==D[1][1]==0
    def raw(n):
        return tr(mm(K(n+2),X,K(24-6-n),X))
    A=mm(K(3),D,K(6))
    assert norm2(A)==raw(4)+raw(6)-2*raw(5)>0
    B=mm(K(1),D,K(2))
    assert mm(K(2),B,K(4))==A
    pi=[[F(1,1+j*j),F(j,1+j*j)],[F(j,1+j*j),F(j*j,1+j*j)]]
    R=diff(K(0),pi)
    assert mm(R,R)==R and mm(K(2),R)!=mm(R,K(2))
    T=tr(mm(R,K(24)))
    Z=tr(K(24))
    for x in (2,4):
        assert tr(power(mm(R,K(2*x),R),12//x))<=T
    G=mm(transpose(D),K(2),D)
    B4=tr(power(mm(transpose(B),B),2))
    assert B4==tr(mm(K(4),G,K(4),G))<=tr(mm(K(7),G,K(1),G))
    left,right=norm2(mm(R,A)),norm2(mm(A,R))
    assert left**6<=T*B4**3*Z**2
    assert right**6<=T**2*B4**3*Z
    assert 0<=norm2(A)-norm2(mm(pi,A,pi))<=left+right
print("35 signed and noncommuting compression cases passed")

# Reconstruct transverse variables and exits from signed 1i curls.
for r in range(3,15):
    def v(x,y,z,i):
        if i==0:
            return (3*y-2*z+5)%11-5 if x==r-1 and min(y,z)>0 and max(y,z)<r else 0
        if x in (0,r) or (z if i==1 else y) in (0,r):
            return 0
        return (x*x+3*y+z*i)%9-4
    nrg=0
    size=0
    for i in (1,2):
        for y,z in product(range(r+(i==2)),range(r+(i==1))):
            y1,z1=y+(i==1),z+(i==2)
            s=0
            for x in range(r):
                curl=v(x,y,z,0)+v(x+1,y,z,i)-v(x,y,z,i)-v(x,y1,z1,0)
                nrg+=curl*curl
                size+=v(x,y,z,i)**2
                s+=curl
                if x<r-1:
                    assert s==v(x+1,y,z,i)
            assert s==v(r-1,y,z,0)-v(r-1,y1,z1,0)
    size+=sum(v(r-1,y,z,0)**2 for y,z in product(range(r+1),repeat=2))
    assert 0<size<=5*r**3*nrg
print("12 axial exit and transverse sums passed")
