"""Exact periodic splitting, likelihood identities and reset obstructions.
Run python -I check_true_masks.py. No third-party packages.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

def distribution(rows, *indices):
    out = defaultdict(F)
    for row, w in rows.items():
        out[tuple(row[i] for i in indices)] += w
    return out

def trial(period, p, q):
    # T = identity plus rank-one reset. Erase if both incident edges reset.
    v = [p, q]
    R = defaultdict(F)
    L = period//2
    for seq in product(range(2), repeat=period):
        x,y = seq[0], seq[L]
        edges = [v[seq[i-1]]*v[seq[i]] for i in range(period)]
        full = [w + (seq[i-1]==seq[i]) for i,w in enumerate(edges)]
        def split(i):
            b = edges[i]*edges[i+1]
            return [(-1,b),(seq[i],full[i]*full[i+1]-b)]
        rest = 1
        for j,w in enumerate(full):
            if j not in (0,1,L,L+1):
                rest *= w
        for (a,u),(c,z) in product(split(0),split(L)):
            if u*z:
                R[x,y,a,c] += F(u*z*rest)
    Z = sum(R.values())
    assert Z == 1+(1+p*p+q*q)**period
    R = {k:w/Z for k,w in R.items()}
    X,Y,A,C,XY,AC,XA,YC = [distribution(R,*k) for k in
                             [(0,),(1,),(2,),(3,),(0,1),(2,3),(0,2),(1,3)]]
    Q = {}
    for (x,a),(y,c) in product(XA,YC):
        base = XA[x,a]*YC[y,c]
        g = XY[x,y]/(X[x,]*Y[y,])
        u = AC[a,c]/(A[a,]*C[c,])
        Q[x,y,a,c] = base*g
        assert R.get((x,y,a,c),0) == base*u
        # Pointwise KL log argument, with no logarithm rounding.
        assert R.get((x,y,a,c),0)/Q[x,y,a,c] == u/g
    assert distribution(Q,0,1)==XY and distribution(Q,2,3)!=AC
    # Square of Cauchy bound on the input likelihood.
    for (x,y),w in XY.items():
        diag = [1+F(v[i]**2,p*p+q*q)*((1+p*p+q*q)**L-1) for i in (x,y)]
        assert w*Z <= diag[0]*diag[1]
    return len(Q)

count = sum(trial(P,p,q) for P in (4,6,8,10) for p,q in ((1,1),(1,2),(3,2)))
for P in range(8,257,4):
    N = 2**P
    Z = 2-F(1,N)
    def c(j):
        def diag(i):
            return F(1,2**i)+(1-F(1,2**i))/N
        return N*diag(j)*diag(P-j)/Z
    assert 0<c(P//4)-c(P//2)<F(2,2**(P//4))
    assert 2*(1/(4*Z))*(c(P//2)-F(1,N))**2 > F(1,18)
for t in range(2,33):
    # 1-lambda >= 1/(8t) by Bernoulli. log 2 >= 1/2.
    assert (1-F(1,8*t))**(4*t)>=F(1,2)
    pi_low = F(1,128*t*t)
    assert pi_low*(F(t**3,2)-1)/2 >= F(t,1024)
print("12 rings,",count,"augmented rows, 63 guard obstructions, 31 loss bounds passed")
