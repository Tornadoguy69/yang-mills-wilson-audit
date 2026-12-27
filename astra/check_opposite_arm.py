"""Exact checks for the diagonal transfer comparator and path weights."""
from fractions import Fraction as F
from math import factorial

def mm(*args):
    a=args[0]
    for b in args[1:]:
        a=[[sum(i*j for i,j in zip(r,c)) for c in zip(*b)] for r in a]
    return a

def diff(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]

g=range(4)
def W(i,j):
    # diagonal energy basis, sign spin flips, auxiliary endpoints swap
    return F(i+j==3)
w=[[W(i,j) for j in g] for i in g]
energ=(0,1,1,2)
count=0
for z in (F(1,2),F(2,3),F(15,16)):
    def K(t):
        return [[(i==j)*z**(t*energ[i]) for i in g] for j in g]
    X=mm(K(1),w,K(1))
    for b in (2,4):
        D=diff(mm(K(b),X),mm(X,K(b)))
        assert D[1][2]==D[2][1]==0
        c=z**2*(1-z**(2*b))
        for h in range(16,42,2):
            for u in range(b,h-4,2):
                i=(u+2-b)//2
                j=h-b-2-i
                M=mm(K(i),D,K(j))
                assert sum(x*x for row in M for x in row)==c*c*(z**(4*i)+z**(4*j))
                count+=1
print(count,"energy-pair commutator checks passed")
for n in range(4,35):
    # a=2^(-2 n^3), jump=2^(-n^2); shortest walk coefficient.
    eps=F(1,2**(n*n))
    a=F(1,2**(2*n**3))
    assert eps**(2*n)==a
    v=[1]+[0]*n
    for m in range(n):
        assert v[n]==0
        v=[(v[j-1] if j else 0)+(v[j+1] if j<n else 0) for j in range(n+1)]
    assert v[n]==1
    assert (eps*7)**n/factorial(n)==eps**n*F(7**n,factorial(n))
print("31 shortest-path checks passed")
