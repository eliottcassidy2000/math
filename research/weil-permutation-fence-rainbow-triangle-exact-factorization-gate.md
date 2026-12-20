# A rainbow triangle is exactly what prevents independent swap-color draws

Color each unordered pair of m named registers, and use that color every time the corresponding swap is used in the full permutation chart. For its uniformly random spanning tree, let N_c be the number of edges of color c. The following conditions are equivalent:

1. The joint vector of color counts is the sum of m!−1 independent categorical draws, each selecting a color (with possibly different probabilities).
2. The color Laplacians commute.
3. No three registers have their three pairs colored with three different colors.

This is for the **full** permutation chart. It includes the [nested larger-label law](https://github.com/eliottcassidy2000/math/blob/b5a24992cb7701c148bca1ae6a65ac26ac161b4b/research/shannon-gilbreath-full-permutation-fence-tree-young-marks.md) and the [laminar split law](https://github.com/eliottcassidy2000/math/blob/2c4cbdb713569d48973118e14abd88f7e314682d/research/weil-gilbreath-full-permutation-fence-laminar-edit-law.md), but does not require a hierarchy. For example every two-coloring factors, even with irregular color classes. At the other extreme, retaining all six swap names of the four-register chart is not an independent categorical law, despite its [exact representation-block factorization](https://github.com/eliottcassidy2000/math/blob/42c67d0d78518dc1a54ba8eaaee59335d64fd945/research/erdos-gilbreath-full-fence-six-pair-tree-law.md).

## Why only triangles matter

Write the color Laplacian as a sum of I−R_s over transpositions s of that color. Disjoint swaps commute, and a pair of distinct swaps sharing a register contributes the difference between the two oriented 3-cycles on those registers. On any three registers, the three cyclically ordered commutators of their three transpositions are the same difference up to the common convention for multiplication. If the triangle uses two colors, the two cross-color contributions cancel. If it is rainbow, the commutator between either two chosen colors has one nonzero contribution supported on that triple. No different triple produces the same 3-cycle, and distinct permutations are linearly independent as operators in the regular representation (apply their linear combination to the identity basis vector). Thus pairwise commutation is exactly the absence of a rainbow triangle.

## Why a noncommuting coloring cannot still accidentally factor

Work on the constant-free real subspace. Let L be the total Laplacian and L_c the color Laplacians. The matrix-tree law is
```
F(w) = det(Σ_c w_c M_c),    M_c = L^(−1/2) L_c L^(−1/2),    Σ_c M_c=I.
```
The sum of all transpositions is central, so L commutes with each L_c. Hence commutation of the M_c and of the L_c are equivalent. Restricting to the constant-free space does not lose a commutator: every L_c annihilates constants and preserves that space. If the M_c commute, simultaneous orthogonal diagonalization gives one categorical factor per eigenvector, with nonnegative entries summing to one.

For the converse, suppose F(w)=∏_j(p_j·w), where p_j are categorical probability vectors. For every real x, substitute w=t·1−x to obtain
```
det(tI−Σ_c x_c M_c)=∏_j(t−p_j·x).
```
Choose u separating all distinct p_j. Let p be the vector with maximal p·u and E its top eigenspace. For any fixed direction x, the largest eigenvalue at u±εx is p·(u±εx) for sufficiently small positive ε. Applying both Rayleigh inequalities to a unit v∈E forces vᵀ(Σ x_c M_c)v=p·x. It follows that v attains the top Rayleigh quotient at u+εx, so it is an eigenvector there. Subtracting its equation at u gives (Σ x_c M_c)v=(p·x)v. Thus E is a joint eigenspace and its orthogonal complement is invariant under every symmetric M_c. Repeating the argument on the complement proves simultaneous diagonalization. This proves necessity without assumptions about irreducibility of determinant factors.

An exact group-algebra check of all 729 three-color assignments on the six pairs of four registers found 279 commuting colorings and 450 noncommuting ones, precisely matching the triangle condition. The proof is size-free. This is a structural test for a prime-register statistic of the fence family, not a theorem about occurrence of its protected primes.
