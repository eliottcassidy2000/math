# Turning on forbidden cells: the sharp eight-site crown rectangle is 6×10

The three-color eight-site crown permits [144 arbitrary directed removals on an all-one rectangle](https://github.com/eliottcassidy2000/math/blob/d16a9cbea2037ae364a5c1db542577c197f34c77/research/euler-gilbreath-crown-optimal-asymmetric-eight-site-bank.md). On an all-zero rectangle the corresponding sharp capacity is **60 arbitrary additions**. The only maximizing dimensions are 6×10 and 10×6. This is a restriction on independently editable shores, not on all possible edits.

One pair of split integral banks, writing each composition as a three-digit word, is
```
row: 017 026 035 116 125 215
col: 017 026 035 044 116 125 134 215 224 314
```
Every pair is forbidden by the third color alone: its count is at least five on the row and four on the column. Unit pivots on the integer hexagon basis certify the indicated read maps are split surjections. As with the all-one case, choose independent bases on both shores with the visible vectors vanishing on all designated reads. Every binary payload then splits off positively and the old factor 44 remains.

For the upper bound, take all zero-neighborhood intersections on the column shore, and for each intersection take all rows zero on it. Every all-zero rectangle enlarges to one of these, and enlarging never decreases read rank. This accounts for rectangles whose pairs do not all fail in the same color. There are 2,592 distinct intersections including empty and full; exact rank products give 60 at 42 nonempty closures, 21 in each orientation. The explicit witness uses a single color even though the upper bound allows the forbidding color to change.

## Exact replay (Python 3)

```python
from math import gcd
from collections import Counter
def comp(n):
    return [(x,y,n-x-y) for x in range(n+1) for y in range(n-x+1)]
A,H=comp(8),comp(5)
shift={(2,1,0):1,(2,0,1):-1,(1,2,0):-1,
       (1,0,2):1,(0,2,1):1,(0,1,2):-1}
M=[[shift.get(tuple(x-y for x,y in zip(a,b)),0) for b in H] for a in A]
Z=[sum(1<<j for j,b in enumerate(A) if any(x+y>8 for x,y in zip(a,b))) for a in A]
C={(1<<len(A))-1}
for z in Z: C |= {z&c for c in C}
assert len(C)==2592
def rank(I,unit=False):
    R=[M[i][:] for i in I]
    t=0
    for j in range(len(H)):
        k=next((k for k in range(t,len(R))
                if (abs(R[k][j])==1 if unit else R[k][j]!=0)),None)
        if k is None: continue
        R[t],R[k]=R[k],R[t]
        for k in range(t+1,len(R)):
            if R[k][j]:
                v=[x*R[t][j]-y*R[k][j] for x,y in zip(R[k],R[t])]
                g=1 if unit else gcd(*v) or 1
                R[k]=[x//g for x in v]
        t+=1
    return t
scores=[]
for c in C-{0}:
    I=[i for i,z in enumerate(Z) if c&z==c]
    J=[j for j in range(len(A)) if (c>>j)&1]
    scores.append((rank(I),rank(J)))
assert max(a*b for a,b in scores)==60
assert Counter((a,b) for a,b in scores if a*b==60)=={(6,10):21,(10,6):21}
def bank(words):
    return [A.index(tuple(map(int,w))) for w in words.split()]
I=bank('017 026 035 116 125 215')
J=bank('017 026 035 044 116 125 134 215 224 314')
assert all(Z[i]>>j&1 for i in I for j in J)
assert rank(I,True)==6 and rank(J,True)==10
```

Neither this construction nor the 144-bit removal bank asserts realization by prime gaps.
