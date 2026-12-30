"""Exact finite trace bookkeeping and posterior list tests, not a proof of interpolation."""
from fractions import Fraction as F
from itertools import product


def mat(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def power(n):
    s=F(1,3)**n
    return [[(1+s)/2,(1-s)/2],[(1-s)/2,(1+s)/2]]


def schur(a,b):
    return [[x*y for x,y in zip(u,v)] for u,v in zip(a,b)]


def tr(a):
    return a[0][0]+a[1][1]


def test(P,d):
    w=P//4
    L=P//2+1
    B=[1,-1]
    W=[[1,F(2,3)],[F(-3,5),0]]
    A=mat(mat(power(1),[[1,0],[0,-1]]),power(w-1))
    Z=tr(power(P))
    M=mat(A,power(L+d-w))
    K=power(P-L-d)
    cross=tr(mat(schur(W,M),K))/Z
    law={(x,y,b): power(1)[x][b]*power(L+d-1)[b][y]*K[y][x]/Z
         for x,y,b in product(range(2),repeat=3)}
    assert sum(law.values())==1
    assert cross==sum(p*B[b]*W[x][y] for (x,y,b),p in law.items())
    g=[[M[x][y]/power(L+d)[x][y] for y in range(2)] for x in range(2)]
    base=[sum(B[b]*p for (x,z,b),p in law.items() if z==y)*2 for y in range(2)]
    assert sum(p*(g[x][y]-base[y])**2 for (x,y,b),p in law.items()) == sum(
        p*(g[x][y]-base[y])**2 for (x,y,b),p in law.items() if x!=y)+sum(
        p*(g[x][y]-base[y])**2 for (x,y,b),p in law.items() if x==y)
    assert F(1,4)+F(L+d-w,P)+F(P-L-d,P)==1
    for x,y in product(range(2),repeat=2):
        assert sum(p*(B[b]-g[x][y]) for (i,j,b),p in law.items() if i==x and j==y)==0
    assert sum(p*((B[b]-base[y])**2-(B[b]-(g[x][y] if x==y else base[y]))**2)
               for (x,y,b),p in law.items()) == sum(
        p*(g[x][y]-base[y])**2 for (x,y,b),p in law.items() if x==y)


if __name__=="__main__":
    for k in range(5,16):
        for d in range(-3,4):
            test(4*k,d)
    print("PASS 77 original-period shifted traces and exponent sums")
