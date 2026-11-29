"""Exact chord, Paley neighbourhood, and guarded Hamilton-cycle replays."""
from itertools import combinations, product
from math import isqrt

p=67
assert all(p%d for d in range(2,isqrt(p)+1))
Q={i*i%p for i in range(1,p)}
assert Q.isdisjoint({-s%p for s in Q}) and len(Q)==33
arc=lambda a,b:(b-a)%p in Q

def unit_chords():
    # z_j-z_i is, up to multiplication by a root of unity, sum_{k=0}^{d-1} zeta^k.
    # Its product with its conjugate equals 1 iff the coefficient vector of the
    # difference from 1 is constant, because Phi_p = 1+x+...+x^(p-1).
    good=[]
    for d in range(1,p):
        pol=[0]*p;pol[0]=-1
        for i,j in product(range(d),repeat=2):pol[(i-j)%p]+=1
        if len(set(pol))==1:good.append(d)
    assert good==[1,66]
    assert next(d for d in range(1,p) if pow(2,d,p)==1)==66
    print("Induced cyclotomic polygon unit steps:",good)

def paley():
    nbs=[{v for v in range(p) if arc(u,v)} for u in range(p)]
    assert all(len(nbs[i]&nbs[j])==16 for i,j in combinations(range(p),2))
    steps={tuple((i*s)%p for i in range(p)) for s in Q}
    edges=[(i,j) for P in steps for i,j in zip(P,P[1:]+P[:1])]
    assert len(edges)==p*33 and len(set(edges))==len(edges)
    def cyclic(t):
        x,y,z=sorted(t)
        return (arc(x,y) and arc(y,z) and arc(z,x)) or (arc(y,x) and arc(z,y) and arc(x,z))
    assert sum(cyclic(t) for t in combinations(range(p),3))==12529
    ap={frozenset((x,(x+s)%p,(x+2*s)%p)) for x in range(p) for s in Q}
    assert len(ap)==2211 and all(cyclic(t) for t in ap)
    swapped=[]
    for mask in range(1<<13):
        w=list(range(p))
        for i in range(13):
            if mask>>i&1:w[5*i],w[5*i+3]=w[5*i+3],w[5*i]
        assert w[-1]==66 and all(arc(u,v) for u,v in zip(w,w[1:]+w[:1]))
        swapped.append(tuple(w))
    rotsteps={P[P.index(66)+1:]+P[:P.index(66)+1] for P in steps}
    assert len(rotsteps|set(swapped))==8224
    print("33 directed chord rings, 12529 cyclic triples (2211 arithmetic), 8224 certified Hamilton cycles")

if __name__=='__main__':
    unit_chords()
    paley()
