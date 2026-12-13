# The unrestricted 32-row additive binary seam needs exactly 48 repairs

The [sharp 16-row repair](https://github.com/eliottcassidy2000/translations/commit/61b816364d54677437356bf0fef35386ae72a99e) and the [quadratic-row law](https://github.com/eliottcassidy2000/math/commit/8b922878594db35884ad2bbafdf24450462610c5) give the expected 32-row value 48. Here it is exact for **arbitrary** row maps, without a Boolean degree restriction. The proof uses the quadratic type of a near-maximal legal clique, not just its polar rank. The corresponding normalized squared dual-cover error is 192.

## Quadratic geometry of legal cliques

For row i∈F2^5 and its covector l_i, put z_i=(i,l_i) in a ten-dimensional vector space with hyperbolic quadratic form Q(x,l)=l(x) and polar form P. Distinct rows are good neighbors exactly when Q(z_i+z_j)=1; otherwise their edge is bad. The points z_i are distinct. Translate one vertex of a good clique to zero. The other m clique points have Q=1 on each point and P=1 on every distinct pair. In their coefficient space the form on a weight-k combination is k(k+1)/2 mod 2. For even m the polar Gram matrix is invertible, and the Gauss sum of this form is
```
sum_(k=0)^m binom(m,k) (-1)^(k(k+1)/2) = Re((1+i)^(m+1)).
```
For m=10 the sum is −32, whereas Q on the whole ambient space has sum +32 (sum over l first). Thus no good clique has size eleven, and there is no larger one.

Given a good clique C and a vertex z outside it whose **only** bad comparison to C is at vertex c, put delta=z+c. It is a nonzero singular vector. For every other d∈C,
```
Q(c+d)=Q(z+d)=1  ==>  P(delta,c+d)=0.
```
Consequently delta is in the orthogonal complement of the span of all differences in C. This orthogonal lens describes every vertex with a single bad comparison.

## Exclude large cliques from a near-optimal graph

* If C has size ten, its nine translated nonzero points are independent. The only possible nonzero dependency from their polar Gram matrix would be the all-one relation, but its quadratic value is 9·10/2=1 mod 2, not zero. The one-dimensional orthogonal complement is the same nonsingular radical line. There is no single-bad-neighbor vertex; zero bad neighbors is impossible by the size-eleven obstruction. So at least 2·22=44 bad edges cross to C. On the 22 outside vertices Turán's bound at clique number at most ten requires another 2·3+8·1=14 bad edges. This gives at least 58 overall.

* Suppose the largest good clique C has size nine. The eight translated points span a nonsingular plus-type space: its Gauss sum is +16 by the displayed formula. Its orthogonal complement is a hyperbolic plane (its Gauss sum is +2 by multiplicativity). The latter has exactly two nonzero singular vectors r,s, with P(r,s)=1. For a vertex with exactly one bad comparison at c, the only possibilities are c+r and c+s. Thus each type can occur at most nine times.

  If k of the 23 outside vertices have just one bad comparison to C, the crossing accounts for at least 46−k errors. Turán's bound on those 23 vertices at clique number at most nine gives another 5·3+4·1=19. To use at most 48 overall therefore requires k>=17. That forces at least eight of one type and nine of the other. For different anchors c,d, all opposed-type pairs c+r,d+s are bad: the original Q(c+d)=1 is toggled by P(r,s)=1 and the complement is orthogonal. There are at least 8·9−9=63 such pairs, a contradiction. This argument does not assume the bad graph is a union of cliques.

Thus any assignment using at most 48 bad edges has good clique number at most eight. Turán's theorem on 32 vertices at clique number eight gives at least 8 binom(4,2)=48 bad edges.

## Attainment and equality

Pull back the legal three-bit row map along a projection F2^5→F2^3, taking the additional two covector coordinates to be zero. For example the [quadratic-row construction](https://github.com/eliottcassidy2000/math/commit/8b922878594db35884ad2bbafdf24450462610c5) supplies one three-bit map. Every comparison between different fibers is good, and all six comparisons within each of the eight fibers are bad. The lower bound is attained. Turán equality also shows that any minimizer's bad-comparison graph is the disjoint union of eight four-cliques; this alone does not classify the underlying covector maps.

This determines the local repair at 32 addresses. It does not control arbitrary higher ranks or manufacture a full mixed Frobenius cover.
