# Four-negative flexible margin: sharp five-over-three clock and unique critical rail

Cycle 146/223, 000079 opening title only, independent finite combinatorics. By the [bounded-state compiler](https://github.com/eliottcassidy2000/math/commit/ef88dbf013c2b460803a72a0367169e679e86e71), four residue-one columns and z zero columns at u=p+1 universally realize all compatible margins iff
    z >= B-floor(5(p-1)/3), p>=5.
At p=4 all columns can be one-sign and B=6, so z=1 is the sharp z by the two-sign symmetry plus the direct one-negative result: z=1 (one negative budget after complement, four positives) works; z=0 fails. The formula also gives 1. We prove the general p>4 case by a complete finite transfer identity. In particular the slope has increased from four-over-three at budget3 to five-over-three at budget4; the critical word is (122)^infinity, not the earlier equality word (012)^a01.

There are 625 states (four digits in 0..4), 594 allowed bulk edges. Define A and the boundary matrices D4,D3,D2,D1 exactly as in 078's general compiler. The entire matrix A^21 equals A^18+5 in min-plus arithmetic (including same finite support). Hence the sharp deficit cost is 3-periodic with increment5 beyond exponent18. Exact diagonal base costs for p=5..25:
5:6, 6:8, 7:10, 8:11, 9:13, 10:15, 11:16, 12:18, 13:20, 14:21, 15:23, 16:25, 17:26, 18:28, 19:30, 20:31, 21:33, 22:35, 23:36, 24:38, 25:40.
They equal floor(5(p-1)/3), proving the formula everywhere.

The unique minimum-mean bulk component has the three states 1221 -> 2212 -> 2122 -> 1221. It has mean 5/3. Shift edge weights to 3k-5. Shortest-path potentials from a zero-length super source have minimum -7 and no negative cycle; 193 zero-slack edges remain. Repeatedly deleting zero-slack vertices lacking a live predecessor or successor leaves exactly those three states and three edges. Thus every minimum-mean closed walk stays on the same 3-clock; no branching minimum-mean cycles. This does not imply uniqueness of finite boundary-optimal walks.

Exact reference replay (Python; pure integer costs, sparse edge relaxation):
```python
from itertools import product
from math import inf
o=4
S=list(product(range(o+1),repeat=o)); I={s:i for i,s in enumerate(S)}; N=len(S)
def edges(d):
    E=[]
    for i,s in enumerate(S):
        for a in range(o+1):
            x=s+(a,)
            n=[1+x[j]-x[j+1]+int(d==j+1) for j in range(o)]
            if min(n)<0: continue
            h=c=0; ok=True
            for q,b in enumerate(n,1):
                for _ in range(b):
                    if c+q>o: break
                    h+=1; c+=q
                    if h>x[0]+1 or (h==x[0]+1 and (d==0 or c<d)): ok=False
            if ok: E.append((i,I[x[1:]],x[0]))
    return E
A=edges(0); D=[edges(d) for d in range(o,0,-1)]
assert len(A)==594
def step(X,E):
    Y=[[inf]*N for _ in S]
    for i,row in enumerate(X):
        for a,b,c in E:
            Y[i][b]=min(Y[i][b],row[a]+c)
    return Y
X=[[0 if i==j else inf for j in range(N)] for i in range(N)]
for l in range(22):
    if l==18: X18=X
    C=X
    for E in D: C=step(C,E)
    p=l+o
    assert min(C[i][i] for i in range(N))==5*(p-1)//3
    if l==21:
        assert all(X[i][j]==X18[i][j]+5 for i in range(N) for j in range(N))
    X=step(X,A)
H=[0]*N
for _ in range(N):
    changed=False
    for a,b,c in A:
        v=H[a]+3*c-5
        if v<H[b]: H[b]=v; changed=True
    if not changed: break
else: raise AssertionError("negative cycle")
Z=[(a,b) for a,b,c in A if H[b]==H[a]+3*c-5]
assert min(H)==-7 and len(Z)==193
U=set(range(N))
while True:
    L=[(a,b) for a,b in Z if a in U and b in U]
    V={a for a,b in L}&{b for a,b in L}
    if V==U: break
    U=V
assert {S[i] for i in U}=={(1,2,2,1),(2,2,1,2),(2,1,2,2)}
assert len(L)==3
```

Archive roots: [full-wheel tent slopes](https://github.com/eliottcassidy2000/math/commit/678e8ccdf5a721e484dc2eac1c88522e57234aec), [odd-wheel critical-cycle transient](https://github.com/eliottcassidy2000/math/commit/41615b6dcc5f5b7c1a48e46a2fe8fee87d2e186e), [adaptive Rule30 Bellman envelope](https://github.com/eliottcassidy2000/math/commit/f42fb483efdcba277e3076a91e2fc3a24cda211d). The shared mechanism is certifying slopes against all named local states by a finite potential, not fitting a single path. The present theorem concerns narrow margin existence, not Rule30's fixed center or a full open Erdős problem.
