# The ternary quartic magic-board rigidity

A finite exact obstruction for independently variable additive-box labels on a 4 by 4 grid. The previous [rational orthogonal quartic construction](nemenyi-quartic-rough-trade-bimagic-orthogonal-dictionary.md) permits 16 distinct scalar shifts, whereas the more restrictive ternary-coordinate analogue of the cubic additive-box construction cannot do so.

## Statement

Let (A(z)=\sum_{i=1}^k z_i A_i\), with each (A_i) a 4 by 4 matrix in {-1,0,1}. Suppose identically as polynomials in independent real z:

* every row and column sum is zero;
* every row and column squared norm is the same polynomial.

Then the 16 coefficient vectors take at most four distinct values. In fact there exists a Latin square of order four such that every matrix coefficient is constant on each symbol class. This is sharp: choose a fixed Latin square and assign any four distinct balanced labels, e.g. scalar coefficient vectors from several ternary coordinates, each summing to zero over the four symbols.

Proof by exhaustive finite classification with replay below. Delete zero matrices and identify equal/opposite matrices, since neither affects the partition of the cells. The coefficient of z_i^2 gives uniform squared norm, and z_i z_j gives equal row/column inner products. The normalized single-matrix list comprises 108 weight-eight and 45 weight-sixteen matrices. The compatibility graph has exactly 24 maximal cliques, all size nine. Each maximal clique jointly partitions the board into four sets of four cells, meeting every row and every column once. Thus any family is in such a clique and is constant on those sets. The 24 partitions are exactly the 576 order-four labeled Latin squares modulo global symbol permutation. This last count is also verified directly by the replay.

## Exact replay (pure Python, no dependencies)

```python
from itertools import product
from collections import Counter

rows = [r for r in product((-1,0,1),repeat=4) if sum(r)==0]
lines = [tuple(range(4*i,4*i+4)) for i in range(4)]
lines += [tuple(range(i,16,4)) for i in range(4)]
def same(a,b):
    return len({sum(a[i]*b[i] for i in l) for l in lines})==1
M=[]
for r,s,t in product(rows,repeat=3):
    u=tuple(-r[i]-s[i]-t[i] for i in range(4))
    if any(abs(x)>1 for x in u): continue
    a=r+s+t+u
    if not any(a) or next(x for x in a if x)!=1: continue
    if same(a,a): M.append(a)
assert len(M)==len(set(M))==153
assert Counter(sum(x*x for x in a) for a in M)=={8:108,16:45}
N=len(M)
adj=[{j for j in range(N) if j!=i and same(M[i],M[j])}
     for i in range(N)]
maximal=Counter()
partitions=set()
clique_hist=Counter()
def dfs(c,can):
    clique_hist[len(c)]+=1
    if not can and not any(j not in c and all(j in adj[i] for i in c)
                           for j in range(N)):
        maximal[len(c)]+=1
        keys=[]; ids=[]
        for j in range(16):
            key=tuple(M[i][j] for i in c)
            if key not in keys: keys.append(key)
            ids.append(keys.index(key))
        assert len(keys)==4
        assert all(len({ids[j] for j in l})==4 for l in lines)
        partitions.add(tuple(ids))
    for k,j in enumerate(can):
        dfs(c+[j],[l for l in can[k+1:] if l in adj[j]])
dfs([],list(range(N)))
assert maximal=={9:24}
assert len(partitions)==24
assert clique_hist=={0:1,1:153,2:828,3:2016,4:3024,5:3024,
                     6:2016,7:864,8:216,9:24}
```

The four-symbol partitions furnish a direct structural analogue of the four size-four tournament classes, not an identified bijection of tournament classes with Latin squares. Along the older [Vitali ternary bridge](https://github.com/eliottcassidy2000/math/commit/acbb721703084db4acc54d5084fdbc7d04a2ee24), [degree-four Walsh overlap](https://github.com/eliottcassidy2000/math/commit/bfe86597beaf136783d6dc140ad7661909c3ed6b), and [connected Latin trades on shared Pythagorean legs](https://github.com/eliottcassidy2000/math/commit/6b115cb032e0cdc87ee62983a18febe38006ddcc), the key is that matching the quadratic form across all eight stars imposes much stronger correlations than matching each star's linear sum.

The obstruction applies only to this independently variable centered ternary chart, not to general affine charts, nonuniform quadratic forms, correlated variable choices, higher-dimensional or larger-alphabet grids, or the existence of primes in quartic trades. It does not establish Andrica or any global statement about prime gaps.