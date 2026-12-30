"""Exact guarded PG-1 comparison in two reflected sign models only."""
from fractions import Fraction as Q
from itertools import product

# X,Y,D+,D-,E+,E-,f+,f-. X can also be a product of two base signs.
states = list(product((-1,1), repeat=8))
C, J, D, H, L = (0,1), (0,2,3), (2,3), (0,4,5), (0,1,4,5,6,7)
def col(i):
    return tuple(Q(x[i]) for x in states)
def add(a,b,s=1):
    return tuple(x+s*y for x,y in zip(a,b))
def mul(s,a):
    return tuple(s*x for x in a)
def run(blind):
    def weight(row):
        x,y = row[:2]
        p = 1
        for j in (0,1):
            d,e,f = row[j+2],row[j+4],row[j+6]
            p *= (2+x*d)*(3+2*d*e)
            p *= (2+e*y)*(3+y*f) if blind else (3+e*f)
        return p
    p = tuple(map(weight,states))
    assert min(p)>0
    groups = {}
    for I in [C,J,D,H,L,(4,5)]:
        bins = {}
        for i,x in enumerate(states):
            bins.setdefault(tuple(x[j] for j in I),[]).append(i)
        groups[I] = [(ix,sum(p[i] for i in ix)) for ix in bins.values()]
    def proj(I,a):
        out = [0]*len(a)
        for ix,total in groups[I]:
            m = sum(p[i]*a[i] for i in ix)/Q(total)
            for i in ix:
                out[i] = m
        return tuple(out)
    def dot(a,b):
        return sum(x*y*w for x,y,w in zip(a,b,p))/Q(sum(p))
    def q(a):
        return add(proj(J,a),proj(D,a),-1)
    def u(a):
        r = proj(H,q(a))
        assert r == proj(L,q(a))
        return r
    x,f = col(0),col(6)
    h = proj(C,f)
    F = dot(h,h)
    gain = dot(q(h),q(h))
    assert F == dot(f,col(7)) > 0
    assert q(h)==q(proj(H,h))
    assert not any(q(f)) and not any(u(proj(H,f)))
    assert proj(H,f)==proj((4,5),f)
    assert dot(f,x)>0 and (gain==0)==blind
    best = Q(0)
    for tau in [Q(1,4), Q(1), Q(7,3)]:
        prev = None
        for n in (0,1,2,4):
            v = x
            accum = mul(0,x)
            seq = [(accum,v)]
            for _ in range(2*n):
                accum = add(accum,v,1/(1+tau))
                v = mul(1/(1+tau),add(v,u(v),-1))
                seq.append((accum,v))
            b = dot(x,add(accum,v,1/tau))
            assert b>0 and (prev is None or b<=prev)
            prev = b
            c = dot(f,x)/b
            w,r = [mul(c,t) for t in seq[n]]
            W = q(w)
            assert dot(f,W)==0
            loss = add(h,add(w,r,1/tau),-1)
            score = dot(f,x)**2/b - tau*F
            lhs = 2*dot(h,W)-dot(W,W)
            assert gain >= lhs == score + tau*dot(loss,loss)
            if not n or blind:
                assert score <= 0
            if n==1 and tau==1 and not blind:
                assert score>0
            best = max(best,score/F)
    assert bool(best)!=blind
    print('blind' if blind else 'visible', 'gain/F', gain/F, 'best certificate/F', best)
if __name__=='__main__':
    run(False)
    run(True)
    print('PASS 24 rational certificates, two reflected 256-state models')
