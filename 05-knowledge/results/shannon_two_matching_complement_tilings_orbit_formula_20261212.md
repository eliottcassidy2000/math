# Two matching cuts always admit complement tilings; three can fail

A marked row-to-column matching π defines a seam reflection of the matrix cells:
```
S_π(i,j)=(π^−1(j),π(i)).
```
A complement tiling assigns a bit to every cell, with opposite bits on each non-fixed pair for every chosen seam. Fixed cells retain their own bits (there is no self-complement rule). This is a different constraint from two half-tilings agreeing where their boundary coordinates coincide.

**Theorem.** For any family of seams, put an undirected edge between each distinct reflected pair. Compatible tilings exist precisely when the resulting graph is bipartite, and then their count is 2^c with c the number of connected components, including isolated cells. For two seams existence is automatic. If the relative matching has port-cycle lengths d_1,...,d_r, the exact exponent is
```
c = (n + sum_(a,b) gcd(d_a,d_b))/2.
```
In particular if the relative matching reverses n ports, the exponent is floor((n+1)^2/4), so n=4 gives 64. This extends [Lagrange's width-four complement count](https://github.com/eliottcassidy2000/math/commit/6bd96bd98291163aaede1303b3d333abf4eb9f4f) to arbitrary relative matchings.

**Proof.** Complementation is proper two-coloring. With two involutions the edges form alternating paths and even alternating cycles (coincident edges can be treated as two edges of different colors), so each component gives one bit. Relabel the columns to make one matching the identity. Its reflection T and the other S generate the cell action R=TS, R(i,j)=(π(i),π^−1(j)), plus T, with TRT=R^−1. Each ordered pair of port cycles contributes gcd(d_a,d_b) orbits under R. Let h be the order of π. In the order-2h abstract dihedral action (one may count the formal group even if the action has a kernel), the rotation contribution to Burnside's count equals h times the number of R-orbits. Every reflection R^kT fixes n cells: the second coordinate of a fixed cell is uniquely determined by the first. Thus the reflection contribution is hn. For reversal there are floor(n/2) two-cycles and (n mod 2) fixed points, giving the displayed square formula.

**The third cut is a real constraint.** Over any finite abelian group of odd order, take three distinct translation matchings π_b(i)=i+b. Each reflection preserves s=i+j, and on that fiber it sends i to s−b−i. A triangle arises by taking three cell labels on that fiber with pairwise sums s−b_1,s−b_2,s−b_3. The equations have a unique solution because doubling is invertible, and the three labels are distinct because the b's are distinct. Thus each pair of cuts can be glued, while all three together cannot. This is a graph cocycle obstruction to complement tilings, not a failure of associativity for matrix composition.

[A crossed-seam multiplication dictionary](https://github.com/eliottcassidy2000/math/commit/72fa969bc23808fdce73403ff3012eb1ef5b17f1) separately distinguishes boundary charting, contraction twists, and finite-precision information loss.
