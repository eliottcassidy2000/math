# The rank cost of a minimal split-Frobenius incompatibility

Let $k\ge 3$ marked primes have two-block partitions, with all four two-bit patterns appearing for every pair. Suppose all proper subfamilies admit commuting lifts on the same order but the full family does not. Then the order has rank at least
$
1+\binom{k}{2}.
$
The [two-layer construction](https://github.com/eliottcassidy2000/math/blob/a34e8e5c5348288929ad82b218882df1eb57461c/research/littlewood-split-frobenius-unbounded-choice-helly-number.md) has rank $k+\binom{k}{2}$. Thus the leading constant $1/2$ is optimal, with only $k-1$ ranks between the bounds. This is an all-arity lower bound, complementary to the [exact small-arity census](https://github.com/eliottcassidy2000/math/blob/d26abdd22e1b4bee96ebf2bbd6d3415ecdb5a3b0/research/gauss-split-frobenius-two-weight-sharp-low-arity-helly.md).

## Cubical boundary proof

Write X for the distinct bit patterns. Repeated patterns do not reduce rank or affect the star criterion: commuting selectors still have a common fixed coordinate, and a star in the projected set can be lifted by choosing a single representative for its center and one representative for each leaf. For each direction i, choose a center c_i witnessing all directions except i. These k centers are distinct because a common center for two omissions would have all directions. The sole missing neighbor at c_i is h_i = c_i XOR e_i. Put C = {c_i} and H = {h_i}, counting holes without multiplicity. The closed cube neighborhood N[C] satisfies N[C] minus H ⊆ X. In particular
$
|X|\ge 1+k^2-\binom{k}{2}-|H|.
$
This also distinguishes budgets with coincident holes: if all k holes coincide, the full rank $k+\binom{k}{2}$ is necessary.

Here is an elementary proof of the small-set vertex-isoperimetric bound used above. A set of c vertices in the d-cube, with $1\le c\le d+1$, has closed neighborhood of size at least $F(d,c)=1+dc-\binom c2$. The singleton case is exact. Otherwise split on a coordinate where the set is not constant; the slice sizes a,b are positive and each is at most d. The within-slice neighborhoods contribute at least $F(d-1,a)+F(d-1,b)=F(d,a+b)+(a-1)(b-1)$. This inductive proof gives the bound without a compression theorem. Equality is realized in the cube by the origin and any c−1 of its neighbors, whose closed neighborhood is the origin, every singleton, and the doubletons meeting the selected singleton set.

## Slices and a dual reading

The argument applies to k tested directions in a larger cube. The chosen centers lie in slices parallel to those directions. A slice containing c centers contributes at least $F(k,c)-c$ occupied patterns. If centers occupy more than one slice, the bound rises to $\binom{k}{2}+k-1$: merging two positive counts a,b loses $ab-1\ge0$ from the summed bound, and the last merge of two counts summing to k loses at least k−2. This slice conclusion is a cubical statement whenever the star criterion is valid for the selected directions; it does not assume arbitrary extra congruences preserve those lifts.

In the dual description the removed words dominate the cube at distance one, because a non-dominated word would be a full-star center. Each omitted direction also has a witness that is dominated via exactly that direction. The isoperimetric bound counts the occupied footprint of these marked witnesses, rather than just the existence of a dominating set.

The archive separates the [marked-lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) problem of preserving named directions, the [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) distinction between a successful local test and its algebraic cost, and [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces), where compatibility of individual certificates does not identify a common one. Here the new cost is rank in the split order. It does not assert global shtuka descent.
