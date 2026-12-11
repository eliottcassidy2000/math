"""Symbolic certificate for arbitrarily many literal +2 tournament ports."""
from collections import Counter
from functools import lru_cache
from itertools import permutations

B=[{3,5,6,8,9}, {0,4,5,6,8,9}, {0,1,3,6}, {1,4},
   {0,2,5,6,7,8,9}, {2,3,6}, {3}, {0,1,2,3,5,6},
   {2,3,5,6,7,9}, {7,5,2,6,3}]
R=(9,7,5,2,6)
E=-2
fix=(E,3,4,8)
sub=[tuple(R[i] for i in range(5) if j>>i&1) for j in range(32)]

def tensor(rev):
    def arc(a,b):
        if a==-1 or b==-1:
            return True
        return (0 if rev else 1) in B[a] if b==E else b in B[1 if rev else 0] if a==E else b in B[a]
    @lru_cache(None)
    def gap(a,b):
        q=Counter()
        for s in sub:
            r=tuple(int(i in s) for i in R)
            if s and not arc(s[-1],b):
                continue
            if (arc(a,s[0]) if s else arc(a,b)):
                q[r+(0,0,0)]+=1
            if a==3 or (not s and b in (4,8)):
                continue
            j=1 if a==E else 2 if not s and b==E else 0
            q[r+tuple(int(i==j) for i in range(3))]+=1
        return q
    out=Counter()
    for w in permutations(fix):
        row=(-1,)+w+(-1,)
        D={(0,)*8:1}
        for a,b in zip(row,row[1:]):
            C=Counter()
            for i,u in D.items():
                for j,v in gap(a,b).items():
                    C[tuple(x+y for x,y in zip(i,j))]+=u*v
            D=C
        for k,c in D.items():
            if all(k[:5]):
                out[k]+=c
    return out

lo,hi=tensor(False),tensor(True)
delta={k:hi[k]-lo[k] for k in lo.keys()|hi.keys() if hi[k]!=lo[k]}
assert delta=={(1,1,1,1,1,0,0,0):2,(1,1,1,1,1,1,0,0):2}
print(len(lo),len(hi),delta)
