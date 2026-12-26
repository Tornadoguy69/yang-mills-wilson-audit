"""Rational interval tests for the conditional-information identities.
Run with python -I check_separation.py. No third-party imports.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

@lru_cache(None)
def small(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    s=sum(2*z**i/i for i in range(1,140,2))
    return s,s+2*z**141/(141*(1-z*z))

@lru_cache(None)
def ln(x):
    x=F(x)
    e=x.numerator.bit_length()-x.denominator.bit_length()
    x=x/F(2)**e
    if x<1:
        e-=1
        x*=2
    a,b=small(x)
    l,h=small(F(2))
    return a+min(e*l,e*h),b+max(e*l,e*h)

def expect(terms):
    terms=[(v,ln(x)) for v,x in terms]
    return tuple(sum(v*part[j] for v,part in terms) for j in (0,1))

def diff(a,b):
    return a[0]-b[1],a[1]-b[0]

def same(a,b):
    assert max(a[0],b[0])<=min(a[1],b[1])

count=0
for p,q in [(2,1),(4,1),(1,1),(3,2)]:
    # Positive symmetric transfer, generally nonuniform Perron wave.
    t=[[1+p*p,p*q],[p*q,1+q*q]]
    k=[[[1,0],[0,1]],t]
    for _ in range(2,21):
        k.append(mm(k[-1],t))
    for L in range(2,6):
        for period in (2*L,4*L):
            g=range(2)
            Z=sum(k[period][i][i] for i in g)
            m=[F(k[period][i][i],Z) for i in g]
            def joint(r,x,y):
                return F(k[r][x][y]*k[period-r][y][x],Z)
            def post(r,x,y,j):
                return F(t[x][j]*k[r-1][j][y],k[r][x][y])
            def information(r):
                return expect((joint(r,x,y),joint(r,x,y)/(m[x]*m[y]))
                              for x,y in product(g,repeat=2))
            def bridge(r):
                # The Perron normalization adds a constant to each difference,
                # hence cancels in the subtractions below.
                return expect((joint(r,x,y)*post(r,x,y,j),post(r,x,y,j)/t[x][j])
                              for x,y,j in product(g,repeat=3))
            if period==4*L:
                def joint4(x,y,z):
                    return F(k[L][x][y]*k[2*L][y][z]*k[L][z][x],Z)
                d=expect((joint4(x,y,z)*post(L,x,y,j),
                          post(L,x,y,j)/post(3*L,x,z,j))
                         for x,y,z,j in product(g,repeat=4))
                same(d,diff(bridge(L),bridge(3*L)))
                for h in range(1,L):
                    assert 0<d[0] and (L-h)*d[1]<=diff(information(h),information(L))[0]
                for x in g:
                    # covariance of the positive conditional two-arm operator
                    assert joint4(x,0,0)*joint4(x,1,1)>=joint4(x,0,1)**2
            else:
                def obs(x,y,i,j):
                    return post(L,x,y,i)*post(L,x,y,j)
                def base(x,i,j):
                    return sum(joint(L,x,z)*obs(x,z,i,j) for z in g)/m[x]
                d=expect((joint(L,x,y)*obs(x,y,i,j),obs(x,y,i,j)/base(x,i,j))
                         for x,y,i,j in product(g,repeat=4))
                b=diff(bridge(L),bridge(period))
                same(d,diff((2*b[0],2*b[1]),diff(bridge(period-1),bridge(period))))
                assert 0<d[0] and d[1]<=2*b[0]
            count+=1
print(count,"short and quartet rings passed with rational logarithm enclosures")
