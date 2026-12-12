# Small affine modules for the renewable tensor selector

The [renewable selector](hadamard_gilbreath_tensor_universal_minimum_fill_selector_20261212.md) uses an odd shared-axis hub. If an arm with N fills and one marked fill is glued to a module with s short and m full entrance modes and to a unique-fill arm, the new count is sN+m. Renewable means there is a different exit triangle present in exactly one full entrance fill and in no short entrance fill. Remarking at that exit gives one marked fill again. All modules here saturate the one-triangle-per-boundary bound; their minimum fills are exactly the indicated local axis choices.

These direct four-factor modules fit both binary moves and larger radix jumps. (2,1) adds 15 flags, (2,2) adds 19, and every move adds six axes. Examples with the larger packets:
- Starting at the standard six-flag hexagon (seed 3), (2,1) constructs 7 with 21 flags and 9 axes.
- The twelve-flag module with (4,1) itself gives a seed of 5 at its exit. Apply (4,1) to reach 21 with 30 flags and 10 axes.
- Starting at 3, use (10,4),(2,1),(10,4),(10,4),(10,4),(10,4),(4,1),(2,1),(10,4),(6,8),(3,11). This constructs 1,000,000,007 with 206 flags and 69 axes.

These are upper bounds, not minimum boundary sizes and not tournament path totals.

## Replay of the modules and size arithmetic

```python
from collections import defaultdict
from itertools import product
import json

P=json.loads(r'''{"2,1":{"U":["0000","0011","1002","1021","2001","2100","2121","2210","2222"],"Y":[[0,2,3,0,0,1,1,2,3],[0,0,3,2,2,1,1,2,3],[3,2,0,0,3,1,1,2,3]],"in":["0000",0],"out":["1002",0]},"2,2":{"U":["0000","0011","1001","1100","1121","1210","1222","2010","2021","2111","2122","2201","2220"],"Y":[[0,2,0,1,1,2,3,2,0,2,3,1,1],[0,0,2,1,1,2,3,2,1,1,3,2,1],[0,0,2,1,1,2,3,2,2,2,3,1,1],[0,0,2,1,1,2,3,2,3,1,1,2,3]],"in":["2111",1],"out":["0011",2]},"4,1":{"U":["0000","0011","1100","1111","1202","1221","2001","2012","2102","2110","2211","2222"],"Y":[[0,1,1,0,3,2,3,1,1,3,0,2],[0,0,1,1,3,2,3,1,1,3,1,2],[0,1,1,0,3,2,3,2,2,3,0,1],[0,0,1,1,3,2,3,2,2,3,1,1],[0,0,1,1,3,2,3,3,1,1,3,2]],"in":["2110",3],"out":["2012",3]},"9,5":{"U":["0000","0111","1001","1022","1110","1212","2002","2010","2101","2112","2200","2211","2222"],"Y":[[3,3,0,2,0,1,0,1,1,0,2,2,3],[3,3,0,2,0,1,0,1,1,0,3,3,2],[3,0,0,2,3,1,0,1,1,3,2,2,3],[3,0,0,2,3,1,0,1,1,3,3,3,2],[3,0,0,2,3,1,0,3,1,1,3,1,2],[0,3,3,2,0,1,1,1,3,0,1,3,2],[0,0,3,2,3,1,1,1,3,3,1,3,2],[0,0,3,2,3,1,1,3,3,1,1,1,2],[0,0,3,2,3,1,2,3,3,2,1,1,1],[0,3,3,2,0,1,3,1,1,0,2,2,3],[0,3,3,2,0,1,3,1,1,0,3,3,2],[0,0,3,2,3,1,3,1,1,3,2,2,3],[0,0,3,2,3,1,3,1,1,3,3,3,2],[0,0,3,2,3,1,3,3,1,1,3,1,2]],"in":["2222",2],"out":["2002",2]},"10,4":{"U":["0000","0111","1001","1022","1110","1212","2002","2010","2101","2112","2200","2211","2222"],"Y":[[3,3,0,2,0,1,0,1,1,0,2,2,3],[3,3,0,2,0,1,0,1,1,0,3,3,2],[3,0,0,2,3,1,0,1,1,3,2,2,3],[3,0,0,2,3,1,0,1,1,3,3,3,2],[3,0,0,2,3,1,0,3,1,1,3,1,2],[0,3,3,2,0,1,1,1,3,0,1,3,2],[0,0,3,2,3,1,1,1,3,3,1,3,2],[0,0,3,2,3,1,1,3,3,1,1,1,2],[0,0,3,2,3,1,2,3,3,2,1,1,1],[0,3,3,2,0,1,3,1,1,0,2,2,3],[0,3,3,2,0,1,3,1,1,0,3,3,2],[0,0,3,2,3,1,3,1,1,3,2,2,3],[0,0,3,2,3,1,3,1,1,3,3,3,2],[0,0,3,2,3,1,3,3,1,1,3,1,2]],"in":["2010",1],"out":["2002",2]},"3,11":{"U":["0000","0111","1001","1022","1110","1212","2002","2010","2101","2112","2200","2211","2222"],"Y":[[3,3,0,2,0,1,0,1,1,0,2,2,3],[3,3,0,2,0,1,0,1,1,0,3,3,2],[3,0,0,2,3,1,0,1,1,3,2,2,3],[3,0,0,2,3,1,0,1,1,3,3,3,2],[3,0,0,2,3,1,0,3,1,1,3,1,2],[0,3,3,2,0,1,1,1,3,0,1,3,2],[0,0,3,2,3,1,1,1,3,3,1,3,2],[0,0,3,2,3,1,1,3,3,1,1,1,2],[0,0,3,2,3,1,2,3,3,2,1,1,1],[0,3,3,2,0,1,3,1,1,0,2,2,3],[0,3,3,2,0,1,3,1,1,0,3,3,2],[0,0,3,2,3,1,3,1,1,3,2,2,3],[0,0,3,2,3,1,3,1,1,3,3,3,2],[0,0,3,2,3,1,3,3,1,1,3,1,2]],"in":["2002",1],"out":["2112",2]},"6,8":{"U":["0000","0111","1001","1022","1110","1212","2002","2010","2101","2112","2200","2211","2222"],"Y":[[3,3,0,2,0,1,0,1,1,0,2,2,3],[3,3,0,2,0,1,0,1,1,0,3,3,2],[3,0,0,2,3,1,0,1,1,3,2,2,3],[3,0,0,2,3,1,0,1,1,3,3,3,2],[3,0,0,2,3,1,0,3,1,1,3,1,2],[0,3,3,2,0,1,1,1,3,0,1,3,2],[0,0,3,2,3,1,1,1,3,3,1,3,2],[0,0,3,2,3,1,1,3,3,1,1,1,2],[0,0,3,2,3,1,2,3,3,2,1,1,1],[0,3,3,2,0,1,3,1,1,0,2,2,3],[0,3,3,2,0,1,3,1,1,0,3,3,2],[0,0,3,2,3,1,3,1,1,3,2,2,3],[0,0,3,2,3,1,3,1,1,3,3,3,2],[0,0,3,2,3,1,3,3,1,1,3,1,2]],"in":["2200",3],"out":["2002",2]}}''')

def vec(w):
    x=1
    for j,a in enumerate(w):
        if a=='1': x <<= 1<<j
        if a=='2': x ^= x << (1<<j)
    return x

def formal(w):return 1<<int(w,3)

def fold(x):
    r=0
    for v in x:r^=v
    return r

def lifts(U):
    n=len(U); h=n//2
    A=[[fold(formal(w[:j]+c+w[j+1:]) for c in '012' if c!=w[j])
        for j in range(4)] for w in U]
    M=defaultdict(list)
    for s in product(range(4),repeat=h):M[fold(A[j][a] for j,a in enumerate(s))].append(s)
    for s in product(range(4),repeat=n-h):
        for t in M.get(fold(A[h+j][a] for j,a in enumerate(s)),()):
            yield t+s

for k,G in P.items():
    U=G['U']; assert fold(map(vec,U))==0
    assert all(sum(a!=b for a,b in zip(x,y))>=2 for j,x in enumerate(U) for y in U[:j])
    Y=sorted(lifts(U)); assert Y==sorted(map(tuple,G['Y']))
    w,a=G['in']; z,b=G['out']
    assert w!=z
    s=sum(F[U.index(w)]==a for F in Y)
    cnt=[F for F in Y if F[U.index(z)]==b]
    assert len(cnt)==1 and cnt[0][U.index(w)]!=a
    assert (s,len(Y)-s)==tuple(map(int,k.split(',')))

def path(N,flags,axes,K):
    for s,m in K:
        N=s*N+m
        flags+=len(P[f'{s},{m}']['U'])+6
        axes+=6
    return N,flags,axes
assert path(3,6,3,[(2,1)])==(7,21,9)
assert path(5,12,4,[(4,1)])==(21,30,10)
assert path(3,6,3,[(10,4),(2,1),(10,4),(10,4),(10,4),(10,4),(4,1),(2,1),(10,4),(6,8),(3,11)])==(1000000007,206,69)
```
