# The degree-57 far equality rectangle has componentwise Latin resolutions

Assume a degree-57 Moore graph attaining [far-side mass fifty](https://github.com/eliottcassidy2000/math/blob/667d7b7ded178ac8c72de4b1cf31952cb0d0c0a0/research/lagrange-moore-positive-relation-mass-fifty-midpoint-obstruction.md). The two disjoint anticomplete Hoffman–Singleton graphs P,Q select a rectangle R=P×Q of 2500 common-neighbor vertices, with a remaining 650-vertex induced 7-regular graph X. This is the far-side counterpart of [the near-side projective-plane resolutions](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md), with two permutation axes rather than two parallel-class indices.

**Component rule.** Every component K of X has size 50m, m an integer. Every rectangle position sees exactly m vertices in K. A size-50 component is a Hoffman–Singleton graph and gives a Latin square of order 50. Different size-50 components give mutually orthogonal Latin squares. Thus in the maximally disconnected case, the equality footprint includes 13 pairwise orthogonal Latin squares of order 50. Neither the maximal component count nor the equality case is asserted to occur.

## Proof

Each vertex of X has one rectangle neighbor in each P-row and each Q-column, so its rectangle neighborhood is a permutation matrix. Write B for the 2500-by-650 incidence matrix, and C for the graph adjacency in X. Taking the X block of the ambient Moore relation A²+A=56I+J yields
```
BᵀB = 56I + J − C − C².
```
No X vertex is adjacent to P or Q, so no other terms enter. For an indicator h=1_K of a component of size s, C h=7h and C²h=49h. Hence BᵀB h=s·1. In particular the vector w=B h has squared norm s², and its coordinate sum is 50s since each column of B has fifty ones. Over the 2500 coordinates, Cauchy–Schwarz is an equality:
```
||w||² = s² = (50s)² / 2500.
```
Therefore w is constant equal to s/50, and this number is integral.

At s=50 all fifty permutation neighborhoods partition the rectangle. Label each cell by its unique incident vertex of K; every label appears exactly once per row and column, defining a Latin square. The component itself is 7-regular of girth five on fifty vertices and attains the Moore bound, hence is Hoffman–Singleton. Given symbols from two distinct size-50 components, their vertices have no adjacency and no common neighbor in X, so their unique common neighbor must lie in R. The corresponding symbols occur together in exactly one cell, giving orthogonality.

This produces a structural equality test for the hypothetical graph. It is not a bound on the maximum number of mutually orthogonal Latin squares of order 50, nor an obstruction to the still-open shallow non-midpoint certificate.
