"""Pure rational checks for CutDensity.md. No third-party modules."""
from fractions import Fraction as F
from itertools import product, combinations

def det2(a,b,c):
    return a*b-c*c

def check_symbol(t):
    rho = F(t,t+1)
    s = (1-rho)**2/rho
    m = 1/rho-rho
    assert m*m==s*(s+4)
    assert (s*(1+rho**2)+2*(1-rho)**2)/(1-rho**2)==m
    # Magnitudes suffice after diagonal rephasing.
    for a,b in product(range(1,9), repeat=2):
        d1 = s/(1+a*a+b*b)
        x,y,z = d1*a*a,d1*b*b,d1*a*b
        assert det2(d1+x,d1+y,z)/(m*m)==d1/(s+4)
        assert m*m*det2(1-x/s,1-y/s,-z/s)==d1*(s+4)
        assert (d1+x)*(1-x/s)-z*z/s==d1
        assert -(d1+x)*z/s+z*(1-y/s)==0
    return 64

def check_forest(lengths):
    # Boundary pinned. Each interior site has one parent, regardless of
    # whether the right axial exit is outside the chosen cut origin cube.
    center = lengths[0]//2
    interior = list(product(*(range(1,l) for l in lengths)))
    parents = {}
    for v in interior:
        w = list(v)
        if v[0]==center:
            w[1]-=1
        else:
            w[0]+= 1 if v[0]>center else -1
        parents[v] = tuple(w)
    def shift(v,i):
        return tuple(x+(i==j) for j,x in enumerate(v))
    def pinned(v):
        return v not in parents or v[0]==center
    # Make an arbitrary trial with all cut axial edges and boundary zero.
    def A(v,i):
        w=shift(v,i)
        if any(v[j]==w[j] and v[j] in (0,lengths[j]) for j in range(4)):
            return 0
        if v[0]==center and i==1:
            return 0
        return (sum((j+2)*x*x for j,x in enumerate(v))+7*i)%19-9
    def potential(v):
        if pinned(v):
            return 0
        w=parents[v]
        if w>v:
            return potential(w)-A(v,0)
        return potential(w)+A(w,0)
    def B(v,i):
        return A(v,i)-(potential(shift(v,i))-potential(v))
    for v,w in parents.items():
        assert B(min(v,w),int(v[0]==center))==0
    def curl(f,v,i,j):
        return f(v,i)+f(shift(v,i),j)-f(shift(v,j),i)-f(v,j)
    count=0
    for v in product(*(range(l+1) for l in lengths)):
        for i,j in combinations(range(4),2):
            if v[i]<lengths[i] and v[j]<lengths[j]:
                assert curl(A,v,i,j)==curl(B,v,i,j)
                count+=1
        if v[0]==center:
            for i in (1,2,3):
                if v[i]<lengths[i]:
                    assert A(v,i)==B(v,i)
    return count

print(sum(check_symbol(t) for t in range(1,41)), "rational symbols,",
      sum(check_forest(ls) for ls in [(4,3,4,5),(6,6,5,4),(8,7,6,5)]),
      "curl and forest checks passed")
