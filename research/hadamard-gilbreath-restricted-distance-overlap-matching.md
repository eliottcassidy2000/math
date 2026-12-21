# Exact cut rank for restricted Gilbreath magnitude palettes

[Lagrange's cut comparison](https://github.com/eliottcassidy2000/math/blob/775ecef094b85a61f56f5c3595787f76d474d3af/research/lagrange-chan-pak-two-apex-hankel-and-gilbreath-cut.md) separates the full distance palette from Rule 90. Here is an exact test when coarser input data restrict the two palettes, not necessarily to the same labels.

Let x_0<...<x_m and y_0<...<y_n be the named allowed magnitudes. Set D_ij=|x_i−y_j|. Apply integral consecutive differences to rows and columns, keeping the first row and column. The interior block is exactly −2L, where
```
L_ij = length((x_(i−1), x_i) intersect (y_(j−1), y_j)).
```
Indeed the change in the x-derivative of |x−y| when y crosses x is −2. Equivalently verify by splitting at the endpoints of the two intervals. The untouched border records ordinary one-sided distances. This is a canonical compression of the part not determined by either single shore.

The bipartite support graph of L is a forest. Sweep the union of breakpoints; each new overlap edge introduces at least one new interval, and at shared breakpoints both intervals are new. Consequently every square minor has at most one nonzero permutation term. Over any field the rank of L equals the maximum matching size using only nonzero overlap lengths in that field. For integer palettes, its kth determinantal divisor is the gcd of products of lengths of all k-edge matchings. For the mixed block of D multiply the kth divisor by 2^k. This gives the entire integral mixed obstruction, not just the rational rank.

## Common endpoints

If x_0=y_0=a and x_m=y_n=b>a, put W=b−a. Let u=L 1 and v=L^T 1. The differenced matrix is
```
[ 0       v^T ]
[ u       -2L ] .
```
Over any field of characteristic not 2, add half the sum of its lower rows to its top row; then add half the sum of right columns to the first column. This yields block diagonal (W/2,−2L). Therefore the rational rank is exactly one plus the matching number. At each odd p the Smith factors over Z_p are those of L together with W (up to units and sorted by valuation); over F_p the extra rank is one iff p does not divide W. In characteristic 2 all mixed entries disappear, and the two border vectors give rank 2 if each is nonzero, 1 if exactly one is, 0 if both vanish. More generally for unequal endpoints the uncompressed rank is between rank(L) and rank(L)+2 over characteristic not 2, with the explicit two border tests still available.

Example: X=(0,2,5,8), Y=(0,3,6,8). The mixed overlap matrix is [2 0 0; 1 2 0; 0 1 2]; full rational rank 4, but the mod-2 border has rank 2. If X=(0,1,2,3,4,5) and Y=(0,4,5), the common-endpoint distance matrix has rank 3 regardless of how many additional distinct x-values are inserted into the first y-interval. For disjoint containing intervals the mixed block is zero. The invariant to retain is interval interleaving with its lengths, not palette cardinality. Applying this recursively to actual consecutive primes still requires a prime-adjacency bound on the attainable palettes.
