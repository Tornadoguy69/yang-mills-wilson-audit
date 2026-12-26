"""Run with Python 3 without -O. All comparisons use fractions and rigorous log enclosures."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import isqrt

def small_log(x):
    assert 1 <= x <= 2
    u=(x-1)/(x+1)
    n=22
    low=2*sum(u**(2*j+1)/(2*j+1) for j in range(n))
    return low,low+2*u**(2*n+1)/((2*n+1)*(1-u*u))

L2,H2=small_log(F(2))

@lru_cache(None)
def log(x):
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    x=x/F(2)**k
    if x<1:
        x*=2
        k-=1
    lo,hi=small_log(x)
    return lo+min(k*L2,k*H2),hi+max(k*L2,k*H2)

def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def tr(a):
    return sum(a[j][j] for j in range(len(a)))

def info(p):
    m=list(map(sum,p))
    n=list(map(sum,zip(*p)))
    assert sum(m)==1
    z=[(v,log(v/m[i]/n[j])) for i,row in enumerate(p) for j,v in enumerate(row)]
    return tuple(sum(v*l[s] for v,l in z) for s in range(2))

def posterior(p):
    g=range(len(p))
    K=[[F(i+1,len(p)+2),1-F(i+1,len(p)+2)] for i in g]
    m=list(map(sum,p))
    uv=mm(list(zip(*K)),mm(p,K))
    r=list(map(sum,uv))
    I,J=info(p),info(uv)
    lo,hi=0,0
    tot=0
    for x,y,u,v in product(g,g,range(2),range(2)):
        P=p[x][y]*K[x][u]*K[y][v]
        Q=uv[u][v]*m[x]*K[x][u]/r[u]*m[y]*K[y][v]/r[v]
        tot+=Q
        ratio=P/Q
        assert ratio==p[x][y]*r[u]*r[v]/(m[x]*m[y]*uv[u][v])
        a,b=log(ratio)
        lo+=P*a
        hi+=P*b
    assert tot==1 and 0<lo<=hi and max(lo,I[0]-J[1])<=min(hi,I[1]-J[0])

cases=post=0
for a,b,c in product(range(1,4),repeat=3):
    W=[[a,b,1],[1,c,2],[2,1,1]]
    T=mm(W,list(zip(*W)))
    for i in range(3):
        T[i][i]+=1
    U=[None,T]
    for _ in range(2,10):
        U.append(mm(U[-1],T))
    for n in range(2,10):
        Z=tr(U[n])
        z=log(F(Z**2,tr(mm(U[n],U[n]))))
        for r in range(1,n):
            P=[[F(U[r][i][j]*U[n-r][j][i],Z) for j in range(3)] for i in range(3)]
            assert list(map(sum,P))==[F(U[n][i][i],Z) for i in range(3)]
            assert 0<z[0]<=z[1]<2*info(P)[0]
            cases+=1
            if r==n//2 and a==1 and b==1:
                posterior(P)
                post+=1
print(cases,"all-split tests and",post,"posterior tests passed")

def sharp(p):
    assert p%4==3 and all(p%i for i in range(2,isqrt(p)+1))
    N=p**4
    k=p**3-p**2+p-1
    M=N+F(p-1,p)*(p-k)
    R=N-1-k+p*p+F(k,p*p)
    h=F(p-1,p)
    # dual isotropic cone has the same size by rescaling the first coordinate
    z=log((N*R)**2/(M**4+k*(h*(p*p+1))**4+(N-1-k)*h**4))
    assert N*R==M**2+k*(h*(p*p+1))**2+(N-1-k)*h**2
    I=[log(N/R)[i]+(p*p-F(k,p*p))/R*log(F(p*p))[i] for i in range(2)]
    assert 0<z[0]<=z[1]<2*I[0]
    if p==3:
        v=list(product(range(p),repeat=4))
        def weight(x,y):
            a,b,c,d=[r-s for r,s in zip(x,y)]
            return p if x==y else F(1,p) if (a*b+c*c+d*d)%p==0 else 1
        T=[[weight(x,y) for x in v] for y in v]
        assert all(sum(row)==M for row in T)
        t2=mm(T,T)
        assert log(F(tr(t2)**2,sum(w*w for row in t2 for w in row)))==z
    print("prime",p,"lower ratio floor / 1000000:",(10**6*z[0])//I[1])
    return z[0]/I[1]
for p in [3,7,31,127,8191]:
    sharp(p)
assert sharp(65519)>F(1998,1000)
