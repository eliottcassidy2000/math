# A pinned path can have a linear number of strictly unsupported reads

The [convex compression result](erdos-pinned-tree-multiprime-convex-steiner-compression.md) can miss more than points tied on a lower-hull face. On every path length d>=1, there is one fixed capacity and fixed endpoint pins whose (2,3)-valuation frontier contains exactly d strictly unsupported points. None is optimal for **any nonzero nonnegative** linear weight, even with ties allowed.

Use capacity 24 and pin 7 units at the left end and 14 at the right. All successive oriented cut masses lie between 7 and 10. Conversely every nondecreasing list in this interval can be realized: place its successive differences at the internal vertices and the leftover at the right endpoint. By factorial valuation the one-cut list is
```
mass     7      8      9     10
(v2,v3) (3,2)  (0,2)  (4,0) (3,1)
```
The first entry is dominated, so write A=(0,2), B=(4,0), C=(3,1). The exact frontier at path length d consists of
```
(4k,   2d−2k)   for 0 <= k <= d,
(4k+3, 2d−2k−1) for 0 <= k <  d.
```
Indeed two C cuts can be replaced by A+B, reducing the binary loss by two at the same ternary loss, so an undominated read uses at most one C. The displayed candidates alternate in increasing binary and strictly decreasing ternary loss, and are therefore all undominated. Integer budget pairs in the second line are feasible but cannot be certified by any family of weighted optimization runs that only collects the optimizing placements.

For positive weights alpha,beta, C cannot minimize even one cut: its cost 3alpha+beta exceeds at least one of 2beta and 4alpha. Equivalently the midpoint of A and B is (2,1), strictly below C in the binary coordinate. The conclusion holds also at the two axis weights; there a pure B or pure A wins strictly. Thus all d points in the second line disappear even from the union of *all* scalar-optimal placements. This differs from [Euler's capacity-six example](https://github.com/eliottcassidy2000/abstract-structures/blob/012a29f20e66ebdb8f6fde999d08eb14c234ff96/research/euler-pinned-tree-multiprime-corridor-frontier.md), where the missing midpoint is still a weighted minimizer for a tie. This theorem concerns the projection onto primes 2 and 3, not the all-prime divisibility order.
