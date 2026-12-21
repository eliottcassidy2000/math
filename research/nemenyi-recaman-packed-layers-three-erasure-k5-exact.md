# The five-layer three-erasure capacity is 1, 2, 2, then 3

In the [packed matching-only model](./nemenyi-recaman-packed-layers-one-erasure.md) on five layers, the exact generator rank after **any three** whole-matching erasures is 1 at p=3, 2 at p=5 and 7, and 3 for every prime p>=11. Here the complete layer graph has ten edges and cycle dimension six. This sharpens the [large-field many-erasure construction](./cauchy-recaman-packed-tournament-many-erasure-sharp-rank.md) in this window and extends the [two-erasure five-layer count](./euclid-recaman-two-matching-erasure-k5-sharp-rates.md).

## Field geometry and explicit high-rank witnesses

The three erased coordinates are independent on the cycle space because removing three edges still leaves K5 connected. To attain rank three exactly, the correction kernel must have dimension three, with its ten edge evaluations forming a ten-point projective arc: no three collinear. In a projective plane over an odd field of order p the arc bound is p+1. Indeed from an arc point there are only p+1 lines, so the size is at most p+2. In the equality case every line through every arc point is a secant. The lines through any external point would then partition the p+2 arc points into pairs, impossible as p+2 is odd. This excludes rank three at 3,5,7 without using any classification of arcs.

For every p>=11 the integers (0,1,2,4,7) supply Cauchy's Vandermonde construction: the ten pair sums are 1 through 9 and 11, distinct even modulo 11. Thus rank three is attained. The same check with (0,1,2,4,7,12), whose sums are positive, distinct, and at most 19, gives full rank 10-t on six layers at every p>=19 and every t from 1 through 4.

For the smaller primes it is convenient to work in the dual U*. In six leaf-edge coordinates (12,13,14,23,24,34) the ten edge coordinate functionals are the six unit rows and the four signed leaf-incidence rows. A transmitted dual subspace W works exactly when it meets the span of each triple of those ten rows only in zero. Rank-two witnesses are:

| p | Two generators of W |
|---|---|
| 5 | (1,3,2,1,0,0), (1,4,4,0,1,1) |
| 7 | (1,3,2,1,0,0), (1,0,5,5,1,0) |

## Exact ternary obstruction

At p=3 the union of the triple spans contains 635 vectors including zero. Thus 94 vectors remain, representing 47 projective points. No two of those 47 points extend to an entirely surviving projective line: for representatives x,y it suffices to check that x+y or x-y is forbidden. This is 1,081 unordered pair tests, all failing. A rank-one witness is (1,1,1,1,1,1). The 47 points have three layer-relabeling orbits, with representatives 011221, 012210, 111111 and sizes 20, 15 and 12. Here rows are normalized by making their first nonzero coordinate 1. To reproduce the relabeling, extend each row to antisymmetric edge labels with root-star labels zero, permute the vertices, then read the cycle 0→i→j→0 at every leaf pair i<j.

```python
from itertools import product, combinations

E = list(combinations(range(1, 5), 2))
unit = [tuple(int(i == j) for j in range(6)) for i in range(6)]
inc = [tuple(int(a == u) - int(b == u) for a, b in E)
       for u in range(1, 5)]
rows = unit + inc

def lin(matrix, coefs, p):
    return tuple(sum(c*x for c, x in zip(coefs, column)) % p
                 for column in zip(*matrix))

def banned(p):
    return {lin(M, c, p) for M in combinations(rows, 3)
            for c in product(range(p), repeat=3)}

bad = banned(3)
good = [x for x in product(range(3), repeat=6)
        if x not in bad and next((v for v in x if v), 0) == 1]
assert len(bad) == 635 and len(good) == 47
assert (1, 1, 1, 1, 1, 1) in good
assert all(any(lin((x,y), (1,s), 3) in bad for s in (1,2))
           for x,y in combinations(good, 2))
for p, M in [
    (5, ((1,3,2,1,0,0), (1,4,4,0,1,1))),
    (7, ((1,3,2,1,0,0), (1,0,5,5,1,0))),
]:
    bad = banned(p)
    assert all(lin(M, c, p) not in bad
               for c in product(range(p), repeat=2) if any(c))
```

This is the matching architecture's capacity, not an obstruction allowing extra intralayer tests. Enough vertices in each layer again protect degree decoding: the initial degree gap is |K|-2 and each lost matching can lower it by at most one. Thus the ternary rank-one case is an exact shift-bank result but is not advertised as a degree-only decoding result on layers of size three. The ordinary-Aut reset remains open.
