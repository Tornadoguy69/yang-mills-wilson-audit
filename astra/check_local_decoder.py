"""Check the doubled high pass and flat coercivity with exact arithmetic."""
from fractions import Fraction as F
from itertools import combinations, product

n=0
for K,s in product((1,2,3,8,15),range(13)):
    H=1-F(s,12)
    b=sum(H**j for j in range(K))*(1-H**K)/12
    assert s*b==(1-H**K)**2
    assert s*b+2*H**K-H**(2*K)==1
    for T in (F(-1),F(0),F(3,4),F(1)):
        h=(s+2-2*T)*b
        assert h>=0 and (s==0 or h>=F(1,144))
        n+=1
# Finite periodic incidences, including wrap faces.
W=4
sites=list(product(range(W),repeat=3))
def unit(e):
    return tuple(int(i==e) for i in range(3))
def shift(x,i):
    return tuple((a+b)%W for a,b in zip(x,unit(i)))
def row(x,i,j):
    return {(x,i):1,(shift(x,i),j):1,(shift(x,j),i):-1,(x,j):-1}
D=[row(x,i,j) for x in sites for i,j in combinations(range(3),2)]
S=[(x,0) for x in sites if x[1]%2==x[2]%2==0]
assert all(len(set(r).intersection(S))<=1 for r in D)
for e,f in product(S,repeat=2):
    assert sum(r.get(e,0)*r.get(f,0) for r in D)==4*int(e==f)
# Gauge frames using rational orthogonal adjoint matrices.
def mv(A,v):
    return tuple(sum(x*y for x,y in zip(r,v)) for r in A)
def dot(u,v):
    return sum(x*y for x,y in zip(u,v))
frames=[((1,0,0),(0,1,0),(0,0,1)),
        ((F(3,5),-F(4,5),0),(F(4,5),F(3,5),0),(0,0,1)),
        ((0,1,0),(0,0,1),(1,0,0))]
for A,B,u,v in product(frames,frames,map(unit,range(3)),map(unit,range(3))):
    assert dot(mv(A,u),mv(A,u))==1
    assert dot(mv(A,u),mv(B,v))==dot(u,mv(tuple(zip(*A)),mv(B,v)))
# K=N^(2/3); beta>=K^4; block width K^(2/3)
assert 2*(1-F(3,2))==-1
assert F(1,2)-F(2,3)<0
assert 4-F(1,2)-4*F(2,3)==F(5,6)
assert 3*F(1,3)-1==0
print(n,"symbol checks,",len(S)**2,"periodic curl pairs, 81 frame checks and powers passed")
