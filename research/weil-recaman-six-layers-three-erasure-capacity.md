# Six packed layers after three whole-matching erasures

Extend [the five-layer exact table](nemenyi-recaman-packed-layers-three-erasure-k5-exact.md) and [the balanced Vandermonde bank](cauchy-recaman-packed-tournament-many-erasure-sharp-rank.md). With six layers the generator capacity after any three erasures is:
```
p:                 3    5    7    11   13   ≥17
generator rank:    5    6    6     6    6     7
```
All odd prime fields are covered. At 5, a triangle push alters three edge vectors while preserving all layer balances; searching these pushes yielded the verified witness.

Orient K₆ from smaller to larger vertex and let U be its ten-dimensional cycle space. Removing any three edges leaves it connected, so projection q_D:U→F_p³ on the erased set is onto. A transmitted map with kernel W works exactly when q_D(W)=F_p³ for every such D: subtract a kernel element to clear the erased coordinates. In a basis of W, the fifteen edge rows must therefore form projective points with no three collinear.

For rank seven, dim W=3 and these points are an arc in PG(2,p). An arc has at most p+1 points for odd p: from an arc point the elementary bound is p+2, and at equality the lines through an external point would partition all p+2 arc points into pairs, impossible. This excludes rank seven for p≤13. At p=3, a four-dimensional W would require a fifteen-point cap in PG(3,3), but the thirteen lines through a point give a bound of fourteen. So rank six is excluded there too.

The following rows are the positive witnesses, in lexicographic edge order starting at 01 and ending at 45. Every column is a circulation. At 17 the conic labels are [17,7,3,2,10,14,12,15,9,13,6,5,11,4,8] (17 means infinity), with nonzero balancing weights [3,3,11,2,1,14,7,16,14,9,9,16,1,9,11]. No pair-sum chart is needed: independently chosen edge labels plus the balance equations suffice. At p≥19 the archived weak-Sidon sextuple (0,1,2,4,7,12) gives the Vandermonde bank directly.

```python
from itertools import product, combinations
E = list(combinations(range(6), 2))
banks = {
    3: [[1,2,2,0,0],[0,1,0,2,0],[0,1,2,0,1],[0,1,2,1,2],[2,1,0,0,0],[1,0,0,0,2],[0,2,0,1,2],[1,2,2,2,0],[2,1,0,0,2],[0,2,2,1,2],[0,0,2,0,1],[1,2,2,1,2],[2,1,0,1,2],[1,1,1,1,0],[0,1,0,1,2]],
    5: [[4,1,4,1],[4,3,0,3],[2,1,1,0],[4,0,0,0],[1,0,0,1],[1,1,3,0],[4,2,2,1],[3,1,0,0],[1,2,4,0],[4,1,1,1],[4,4,0,3],[2,4,2,4],[2,0,1,4],[3,4,3,3],[3,0,1,2]],
    7: [[1,2,5,0],[6,3,5,2],[1,3,5,1],[2,4,2,2],[4,2,4,2],[5,0,2,6],[5,1,3,2],[1,6,0,4],[4,2,0,2],[4,1,6,3],[5,4,3,3],[2,5,5,2],[0,6,2,6],[3,6,5,0],[1,6,0,1]],
    11: [[7,5,3,3],[3,9,3,8],[0,3,4,6],[6,8,5,5],[6,8,7,0],[0,6,10,9],[8,0,7,2],[2,3,8,7],[8,7,0,7],[7,0,7,5],[9,8,6,4],[9,7,0,8],[9,4,7,3],[6,10,0,10],[4,1,4,8]],
    13: [[3,11,3,3],[5,4,9,6],[11,12,2,4],[4,2,4,8],[3,10,8,5],[0,12,7,1],[10,8,4,4],[1,5,3,10],[5,12,2,1],[6,9,6,8],[1,3,11,10],[11,4,12,2],[7,0,7,8],[7,3,5,8],[0,10,12,10]],
    17: [[0,0,3],[3,4,11],[11,16,14],[2,4,8],[1,10,15],[14,9,7],[7,16,5],[16,2,13],[14,7,12],[9,15,8],[9,3,1],[16,12,9],[1,11,2],[9,2,8],[11,3,7]],
}
for p, W in banks.items():
    d = len(W[0])
    for v in range(6):
        for j in range(d):
            assert sum(((a == v) - (b == v))*W[i][j]
                       for i,(a,b) in enumerate(E)) % p == 0
    for A, B, C in combinations(W, 3):
        for i in range(3):
            for tail in product(range(p), repeat=2-i):
                c = (0,)*i + (1,) + tail
                assert any((c[0]*a+c[1]*b+c[2]*z) % p
                           for a,b,z in zip(A,B,C))
    F = [list(row) for row in W]
    r = 0
    for j in range(d):
        s = next((i for i in range(r,15) if F[i][j] % p), None)
        if s is None: continue
        F[r], F[s] = F[s], F[r]
        b = pow(F[r][j] % p, -1, p)
        F[r] = [b*x % p for x in F[r]]
        for i in range(r+1,15):
            q = F[i][j]
            F[i] = [(x-q*y) % p for x,y in zip(F[i],F[r])]
        r += 1
    assert r == d
```

This certifies the matching-only generator rank, not a reset by ordinary group Aut. Like the named moves in [the ternary Chan–Pak/Recamán archive](../05-knowledge/results/recaman_joint_ternary_followup_20261201/README.md), the matching addresses do the work rather than aggregate edge counts.
