# A second 24 in the 24-tile Mondrian pattern: sharp affine side gap

Starting from [Freeman Slaughter's pinned coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv), independently check 24 equal-area integer nonsquare tiles, no rotated duplicate, and one tile covering each of the 156 open compressed cells. The coordinate gcds are 1 horizontally and 2 vertically. Thus the primitive integer axis frame is W=16128, H=6600, with tile area A=4435200. A scale (a,b) gives dimensions (Wa,Hb). The gcds of the primitive coordinate sets are both 1, so an axis scaling gives integer coordinates if and only if a,b are positive integers. Translation makes no difference after setting the lower coordinate on each axis to zero.

**Result.** The smallest *positive* difference of board sides is **24**, achieved in two infinite families. Every positive integral (a,b) with that gap is automatically valid: every tile is nonsquare and the 24 unordered shapes are all different. The least-area realization at that gap is 2145024 × 2145000, with area 4601076480000. The two families, with t any nonnegative integer, are
```
(a,b) = (133+275t, 325+672t) or (142+275t, 347+672t).
```

Proof: W=24·672, H=24·275 and gcd(672,275)=1. Solve 672a−275b=±1 by the Euclidean algorithm. Positive solutions are exactly the displayed families; within each, area increases in t. For widths w_i and primitive heights A/w_i, the oriented dimensions remain distinct under any axis scale. A rotated duplicate, or a square if i=j, occurs iff a*w_i*w_j=b*A. For the two families gcd(a,b)=1, so a must divide A. Since A=2^8·3^2·5^2·7·11, reduce its 324 divisors modulo 275. The only a that solves either congruence is 1792, with b=4379 in the minus family. But 4379=29·151, whereas each w_i divides A. The product w_i*w_j cannot contain 29, so this last case is also valid. Equivalently, the obstruction splits into a linear lattice and a finite set of forbidden positive rational slopes. The result cannot be read off the piece count.

**Known square and scope.** At gap zero the primitive scale is (a,b)=(275,672), giving side 4435200. Our own rotated-pair test also passes there. The [upstream classification](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md) already gives that square and a computer-assisted piece-count minimum. This note neither reproduces that global classification nor excludes smaller side gaps for different patterns with more tiles. The in-pattern rectangular minimum area (without requiring gap 24) is a different optimization: (1,1) fails on pairs (1,11),(2,18), but the supplied (1,2) passes.

## Compact arithmetic replay

```python
from itertools import product, combinations_with_replacement
A = 4435200
w = [768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
D = {2**i*3**j*5**k*7**l*11**m
     for i,j,k,l,m in product(range(9),range(3),range(3),range(2),range(2))}
assert len(D) == 324 and all(A % x == 0 for x in D)
assert [(a,s) for a in sorted(D) for s in (1,-1)
        if (672*a-s)%275 == 0] == [(1792,-1)]
assert 4379 == 29*151 and A % 29
assert len(set(w)) == 24 and all(A % x == 0 for x in w)
for a,b in [(133,325),(142,347),(275,672),(1,2)]:
    assert all(a*x*y != b*A for x,y in combinations_with_replacement(w,2))
assert 16128*133-6600*325 == 24
assert 16128*142-6600*347 == -24
```

The geometry behind the factorization is [one-axis shape rigidity](https://github.com/eliottcassidy2000/math/blob/b4d2f27c17a925ce10a05dec0afc70fa36b0b097/research/mondrian-one-abstract-axis-graph-polynomial-layout-test.md): solve the shape once, then keep coordinate denominators and the rotation marks. On a different primitive integer template of constant area A, gap gcd(W,H) has the same recipe: two affine progressions, and every possible obstruction has its horizontal multiplier among the divisors of A.
