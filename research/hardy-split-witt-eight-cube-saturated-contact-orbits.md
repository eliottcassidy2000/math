# Four named contact profiles at the saturated eight-cube boundary

The [eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md) determines how many centers and isolated marks coexist. At its saturated 32-center end there are exactly **four cube-isometry classes**, distinguished by the number of coordinate directions actually used by the 16 named contacts. Those direction counts are 1, 2, 4, 8. This classifies the contact matching with its geometric address; it is not a new claim on the classical size of a perfect code.

Each parity shore of a 32-center board has size 16 because its eight open neighbors per center are disjoint and fill at most 128 points. Equality makes every opposite point adjacent to exactly one center. Conversely any two full shores give a board; each cross degree is one.

## Why the shores are extended Hamming cosets

Translate a shore by one of its centers to make it even and contain zero. Its distance-four condition precludes weights 1, 2 and 3. Each weight-three odd word is covered exactly once by a weight-four center, so the weight-four supports form a Steiner S(3,4,8), with 56/4=14 blocks. The only remaining center must cover all eight weight-seven words, hence is the all-one vector. Blocks of the Steiner system occur in complementary pairs: for a given block, exactly twelve others intersect it in two points by the pair replication count of three, and these exhaust all the point intersections with it. The remaining block is disjoint. Deriving at one point gives the Fano plane S(2,3,7), whose lines determine the blocks through that point and hence all blocks via complementary pairs. Thus the normalized shore is a coordinate permutation of RM(1,3), the affine Boolean functions on eight points. This also gives an elementary instance of the [Steiner systems associated to extended perfect codes](https://arxiv.org/abs/0903.5049).

Write the shores as L and b+M after normalization, where L,M are two such linear subspaces and b is odd. A direction e_i occurs precisely when b+e_i belongs to L+M, and its multiplicity is then |L∩M|: solve x=y+b+e_i for x∈L, y∈M. If d=dim(L∩M), exactly 16/2^d of the named coordinate directions occur. The all-one vector forces 1≤d≤4. Relabeling neither erases nor changes this dimension, even if it swaps shores.

## Exact labeled census and rigidity

There are 30 direction subspaces (8!/1344), eight cosets in each parity per subspace, and 57,600 labeled full boards. Fixing L, the numbers of direction subspaces M at d=4,3,2,1 are 1,7,14,8; their odd cosets form exactly one orbit at each d under the coordinate-and-translation stabilizer of L. Thus the four global board orbit sizes, in order of 1,2,4,8 contact directions, are 1,920; 13,440; 26,880; 15,360. The class with one contact direction is the translated-copy case. At the other extreme all eight directions appear, twice each, despite having identical unmarked 16-edge matching.

A standalone finite replay uses only coordinate permutations and translations:
```python
from itertools import permutations
from collections import Counter
P=list(permutations(range(8)))
def key(S): return tuple(sorted(S))
def move(x,p): return sum(((x>>i)&1)<<p[i] for i in range(8))
L=key(sum(((b^((a&t).bit_count()&1)))<<t for t in range(8))
      for a in range(8) for b in range(2))
spaces={key(move(x,p) for x in L) for p in P}
aut=[p for p in P if key(move(x,p) for x in L)==L]
assert len(spaces)==30 and len(aut)==1344
dists=Counter(len(set(L)&set(M)) for M in spaces)
assert dists=={16:1,8:7,4:14,2:8}
B={key(x^b for x in M):len(set(L)&set(M)) for M in spaces
   for b in range(256) if b.bit_count()%2}
assert len(B)==240
unused=set(B)
sizes={}
while unused:
    X=next(iter(unused))
    orbit=set()
    for p in aut:
        Y=[move(x,p) for x in X]
        orbit.update(key(x^l for x in Y) for l in L)
    assert len({B[Y] for Y in orbit})==1 and B[X] not in sizes
    sizes[B[X]]=len(orbit)
    unused-=orbit
assert sizes=={16:8,8:56,4:112,2:64}
```
This gives an exact instance of the seminar's distinction between an abstract matching and a matching carrying named cube directions. The scalar mark counts alone cannot see the difference. It does not classify larger perfect faces or supply arithmetic descent.
