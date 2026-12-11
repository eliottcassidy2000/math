"""Unsigned five-port polynomial and exact top-degree certificate."""
from collections import Counter
from functools import lru_cache
from itertools import permutations

B=[{3,5,6,8,9}, {0,4,5,6,8,9}, {0,1,3,6}, {1,4},
   {0,2,5,6,7,8,9}, {2,3,6}, {3}, {0,1,2,3,5,6},
   {2,3,5,6,7,9}, {7,5,2,6,3}]
fixed=(0,1,3,4,8)
old=(9,7,5,2,6)
subs=[(z,tuple(old[i] for i in range(5) if z>>i&1)) for z in range(32)]
def arc(a,b):
    return a==-1 or b==-1 or b in B[a]

@lru_cache(None)
def gap(a,b):
    of=Counter()
    for mask,sel in subs:
        if sel and not arc(sel[-1],b):
            continue
        if arc(a,sel[0] if sel else b):
            of[mask,(0,0,0,0)]+=1
        if a==3 or (not sel and b in (4,8)):
            continue
        first=a in (0,1)
        last=not sel and b in (0,1)
        i=3 if first and last else 1 if first else 2 if last else 0
        of[mask,tuple(int(j==i) for j in range(4))]+=1
    return of

D=Counter()
for w in permutations(fixed):
    w=(-1,)+w+(-1,)
    A={(0,(0,0,0,0)):1}
    for a,b in zip(w,w[1:]):
        X=Counter()
        for (m,r),v in A.items():
            for (n,s),u in gap(a,b).items():
                if m&n==0:
                    X[m|n,tuple(i+j for i,j in zip(r,s))]+=v*u
        A=X
    for (m,r),v in A.items():
        if m==31:
            D[r]+=v

assert len(D)==36
deg=Counter()
starts=Counter()
for s,v in D.items():
    deg[sum(s)]+=v
    if sum(s)==4:
        starts[s[1]+s[3]]+=v
assert dict(deg)=={0:3129,1:14559,2:25404,3:19638,4:5664}
assert dict(starts)=={1:2832,2:2832}
print(sorted(D.items()))
print('degree totals',dict(deg),'top terms by gated starts',dict(starts))
