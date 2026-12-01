"""Construct five positive tetrahedral summands on each side of a prescribed gap.
Python 3. Examples:
  python replay.py
  python replay.py --target 1000000007 --gap 1 --modulus 29
  python replay.py --target 1000000007 --gap 20 --split --modulus 29
The modular seed finder here is deliberately elementary, O(m).
"""
import argparse
from math import gcd, isqrt
from collections import defaultdict
from itertools import combinations_with_replacement


def F(n):
    return (n**3-n)//6


def ordinary(a, b, t):
    return ((t, t-a-b, t+1-a, t+1-b),
            (t+1, t+1-a-b, t-a, t-b))


def split(w, u):
    return ((w-7*u, w+3*u-4, w+5*u+3, w-u+3),
            (w-7*u+1, w+3*u+5, w+5*u-2, w-u-2))


def ht(xs):
    return sum(map(F, xs))


def validate(x, y, h):
    assert len(x) == len(y) == 5 and min(x+y) >= 2
    assert sum(x) == sum(y) and sum(v*v for v in x) == sum(v*v for v in y)
    assert ht(y)-ht(x) == h


def largest(lo, step, fn, limit, cap=None):
    """Largest argument on an increasing progression with fn(arg) <= limit."""
    assert fn(lo) <= limit
    if cap is None:
        hi = 1
        while fn(lo+step*hi) <= limit:
            hi *= 2
    else:
        hi = (cap-lo)//step+1
    low = 0
    while low+1 < hi:
        mid = (low+hi)//2
        if fn(lo+step*mid) <= limit:
            low = mid
        else:
            hi = mid
    return lo+step*low


def near(target, h, m, r, use_split=False, a=1):
    assert h > 0 and m > 0 and a > 0 and h % a == 0
    if use_split:
        assert h == 20
        board, floor = split, 6
    else:
        b = h//a
        board, floor = lambda t, u: ordinary(a, b, t), a+b+2
    step = m*gcd(m,6)
    ports = {F(s)%m:s for s in range(1+step, 1, -1)}
    base = lambda t: ht(board(t,0)[0])
    choices = [(base(t)+F(s),t,s) for t in range(floor,floor+step)
               if (s := ports.get((r-base(t))%m)) is not None]
    _, t0, s0 = min(choices)
    if base(t0)+F(s0)>target:
        raise ValueError("target below this constructor's modular seed")
    s = largest(s0, step, F, target-base(t0))
    w = largest(t0, step, base, target-F(s))
    u = largest(0, step, lambda i:ht(board(w,i)[0]), target-F(s), w//14) if use_split else 0
    x,y = (part+(s,) for part in board(w,u))
    validate(x,y,h)
    assert ht(x)<=target and ht(x)%m==r%m
    return x,y


def triple_seeds(h):
    """Exhaustive triple shapes with one lower index pinned at zero."""
    n=2*h
    divs=set()
    for j in range(1,isqrt(n)+1):
        if n%j==0:
            divs.update((j,-j,n//j,-(n//j)))
    for a,b in combinations_with_replacement(sorted(divs),2):
        c,r=divmod(n,a*b)
        if r or c<b:
            continue
        S=a+b+c
        D=2*(a*a+b*b+c*c)-S*S
        if D>=0:
            d=isqrt(D)
            if d*d==D and (S+d)%2==0:
                yield (0,(S-d)//2,(S+d)//2),(a,b,c)


def near_three(N,h,m,r):
    """Uses three active terms only when a gap-h triple exists."""
    x,y=next(triple_seeds(h),(None,None))
    if x is None:
        raise ValueError("no three-active seed for this gap")
    L=m*gcd(m,6)
    floor=2-min(x+y)
    P=lambda t:ht(tuple(v+t for v in x))
    ports={F(s)%m:s for s in range(1+L,1,-1)}
    seeds=[(P(t)+F(s),t,s) for t in range(floor,floor+L)
           if (s := ports.get((r-1-P(t))%m)) is not None]
    cost,t0,s0=min(seeds)
    f=largest(2,L,F,N-cost)
    s=largest(s0,L,F,N-F(f)-P(t0))
    t=largest(t0,L,P,N-F(f)-F(s))
    x,y=(tuple(v+t for v in row)+(s,f) for row in (x,y))
    validate(x,y,h)
    assert ht(x)<=N and ht(x)%m==r%m
    return x,y


def exact(N, h, distinct=False):
    """Exact five-positive query, with no edit bound. None certifies failure."""
    assert N >= 0 and h >= 1
    cap=2
    while F(cap+1) <= N+h:
        cap += 1
    indices=range(2,cap+1)
    pairs=defaultdict(list)
    for a,b in combinations_with_replacement(indices,2):
        if F(a)+F(b) <= N+h:
            pairs[F(a)+F(b)].append((a,b))
    def reps(M):
        for a,b,c in combinations_with_replacement(indices,3):
            cost=F(a)+F(b)+F(c)
            if cost+2*F(c)>M:
                continue
            for d,e in pairs.get(M-cost,()):
                if c<=d:
                    yield (a,b,c,d,e)
    def moments(v):
        return sum(v),sum(i*i for i in v)
    tops=defaultdict(list)
    for y in reps(N+h):
        if not distinct or len(set(y))==5:
            tops[moments(y)].append(y)
    best=None
    for x in reps(N):
        if distinct and len(set(x))<5:
            continue
        for y in tops.get(moments(x),()):
            if distinct and set(x)&set(y):
                continue
            edit=max(abs(i-j) for i,j in zip(x,y))
            if best is None or edit<best[0]:
                best=edit,x,y
    return best

def self_test():
    for p in (5,7,11,13):
        for k in (3,4):
            for A in range(p):
                vals={(s**3-s+k*t**3+A*t)%p for s in range(p) for t in range(p)
                      if (3*s*s-1)%p or (3*k*t*t+A)%p}
                assert len(vals)==p
    for a in range(1,20):
        for b in range(1,20):
            t=a+b+11
            x,y=ordinary(a,b,t)
            validate(x+(2,),y+(2,),a*b)
    for w in range(100,120):
        for u in range(w//14+1):
            x,y=split(w,u)
            validate(x+(2,),y+(2,),20)
    for h in (1,3,20,105):
        for m in (1,2,3,11,36,49,97):
            for r in range(m):
                for s in (False,True) if h==20 else (False,):
                    near(10**12+r,h,m,r,s)
    assert list(triple_seeds(1))==[]
    for h in (2,20,70):
        for m in (1,2,3,11,21,25):
            for r in range(m):
                near_three(10**12+r,h,m,r)
    print("finite field, identity and selector tests passed")


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--target',type=int)
    p.add_argument('--gap',type=int,default=1)
    p.add_argument('--modulus',type=int,default=1)
    p.add_argument('--residue',type=int)
    p.add_argument('--three',action='store_true')
    p.add_argument('--exact',action='store_true')
    p.add_argument('--distinct',action='store_true')
    p.add_argument('--split',action='store_true')
    p.add_argument('--factor',type=int,default=1)
    a=p.parse_args()
    if a.target is None:
        self_test()
    elif a.exact:
        print(exact(a.target,a.gap,a.distinct))
    else:
        r=a.target if a.residue is None else a.residue
        if a.three:
            x,y=near_three(a.target,a.gap,a.modulus,r)
        else:
            x,y=near(a.target,a.gap,a.modulus,r,a.split,a.factor)
        print(x,ht(x),'->',y,ht(y),'under by',a.target-ht(x))
