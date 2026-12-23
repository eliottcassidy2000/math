"""Exact upper layers for a chain and two independent marked apices."""
from itertools import product
from fractions import Fraction as F
import numpy as np


def steps(st,c):
    rev,p,q,r=st
    u,v=c>>1,c&1
    if rev:
        u,v=v,u
    yield rev,u,q,r
    if q or u:
        yield rev,p,v+1,r
    if r or v:
        yield rev,p,q,1


def matrices():
    state=list(product(range(2),range(2),range(3),range(2)))
    transitions=np.zeros((4,24,24),dtype=np.int64)
    x=np.zeros((1,24),dtype=np.int64)
    y=np.zeros((24,1),dtype=np.int64)
    for i,(rev,p,q,r) in enumerate(state):
        x[0,i]=int((p,q,r)==(0,0,0))
        y[i,0]=int(p==0 and (q==1 or q==rev==0))
        for c in range(4):
            for u in steps(state[i],c):
                transitions[c,i,state.index(u)]+=1
    for c in (0,3):
        z=transitions[c].copy()
        for j in range(1,4):
            z=z@(transitions[c]-j*np.eye(24,dtype=np.int64))
        assert not z.any()
    return transitions,x,y


T,X,Y=matrices()


def value(n,mid):
    z=X
    for c in '3'*n+mid+'0'*n:
        z=z@T[int(c)]
    return (z@Y).item()


COEFF={
    '': (15,-22,4,13,-8,2),
    '0': (15,-33,8,26,-20,6),
    '1': (17,-34,8,27,-20,6),
    '2': (19,-36,8,27,-20,6),
    '10': (17,-51,16,54,-50,18),
    '20': (19,-54,16,54,-50,18),
}


def h(n,mid):
    return sum(a*x**n for a,x in zip(COEFF[mid],(1,2,3,4,6,9)))


def formulas():
    for mid in ('','0','1','2','3','10','20','31','32'):
        base={'3':'0','31':'10','32':'20'}.get(mid,mid)
        for n in range(1,7):
            assert h(n,base)==value(n,mid)
    r=F(2,3)
    for odd,pairs in [(0,[(6,5),(5,3),(3,1)]),(1,[(5,3),(3,0)])]:
        k=13
        for d,t in pairs+([(1,None)] if not odd else []):
            err=F(0 if odd else 1,3)+8*r**(k+odd)+8*r**(k-2*d)+4*3**d*F(1,2)**k
            assert err<(F(2,3) if t is None else r**(-t)-r**(1+t+odd))


def census(k,odd):
    # All top candidates must have identical outer guards, as proved in the note.
    radius=min(k,5 if odd else 6)
    guard=k-radius
    x,y=X,Y
    for _ in range(guard):
        x=x@T[3]
        y=T[0]@y
    for _ in range(radius):
        x=np.vstack([x@tt for tt in T])
        y=np.hstack([tt@y for tt in T])
    if odd:
        y=np.hstack([tt@y for tt in T])
    found=[]
    for i in range(0,len(x),128):
        block=x[i:i+128]@y
        for _ in range(2):
            a=int(block.max())
            if a==0:
                continue
            found.append((a,int(np.count_nonzero(block==a))))
            block[block==a]=0
    best=sorted({z for z,n in found},reverse=True)[:2]
    sizes=[sum(n for z,n in found if z==a) for a in best]
    expected=[h(k,'1'),h(k,'2')] if odd else [h(k,''),h(k-1,'10')]
    assert best==expected and sizes==([1,1] if odd else [1,2])
    print(2*k+odd,best,sizes)


def digits():
    for p,period in ((7,6),(23,11),(61,60)):
        assert pow(2,period,p)==pow(3,period,p)==1
        rows=[]
        for mid in ('','1','2','10'):
            offset=int(mid=='10')
            rows.append([k for k in range(period) if h(k+period-offset,mid)%p==0])
        if p==7:
            assert rows==[[4],[3],[3],[]]
        if p==23:
            assert rows[0]==rows[1]==[9]
        if p==61:
            assert rows[0]==[20]
        print(p,rows)
    data=[(7,6,4,'',6,4),(7,6,3,'1',4,0),(7,6,3,'2',2,3),
          (23,11,9,'',16,2),(23,11,9,'1',11,14),(61,60,20,'',51,56)]
    for p,period,n,mid,q,d in data:
        assert h(n,mid)%(p*p)==p*q
        assert (h(n+period,mid)-h(n,mid))%(p*p)==p*d


if __name__=='__main__':
    formulas()
    digits()
    for k in range(2,13):
        if k>=4:
            census(k,0)
        census(k,1)
