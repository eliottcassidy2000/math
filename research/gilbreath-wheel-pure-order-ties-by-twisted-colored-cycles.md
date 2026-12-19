# Pure arbitrary-order wheel ties from a twisted two-sheet cycle

[The third-order four-hole example](https://github.com/eliottcassidy2000/math/blob/593f925b1b45905a2c8e30a6a48e527cdf2a1f9b/research/gilbreath-wheel-third-order-tie-two-disjoint-prime-marks.md) forgets whether two collision edges meet. The following construction isolates **any single order k≥3** of the unguarded-hole generating function, with a literal two-sheet twist. For any prescribed cutoff B containing k selected primes greater than 2k, there are two phase tests on 2k holes which agree at all other moment orders exactly. Their earlier cutoff distributions agree until the last selected prime enters. The offsets depend on the prescribed cutoff; no claim of an arbitrary-order all-cutoff family is made.

## Named CRT construction

Mark 0. Pick distinct primes p_1,...,p_k>2k up to B. Give the same 2k named holes two colored collision graphs:
- A consists of two disjoint k-cycles, with edge colors 1,...,k in cyclic order on each.
- B consists of one 2k-cycle, with that same color word repeated twice.

At p_i identify the two endpoint pairs of color i (a two-edge matching); assign each of its pairs and each unpaired hole a different nonzero residue. There are 2k−2 such residue labels available easily. At every other prime through B put all holes in residue 0. CRT provides distinct positive offsets with precisely these named collisions through the prescribed cutoff. Condition uniformly on phases at which the mark survives.

For a subset S of j holes let e_i(S) be the number of color-i edges with both ends in S. At p_i the probability that all S survive is
```
       (p_i−1−j+e_i(S))/(p_i−1).
```
The other primes contribute 1 to that probability (conditional on the mark). This is the finite field observation behind the [all-order Mertens expansion](https://github.com/eliottcassidy2000/math/blob/857906d0062211fbc3700d771aad66e221113fb6/research/euler-gilbreath-fence-all-order-mertens-polynomial.md).

## Exact pure-order difference

Let G_X(z)=E[z^(number of surviving holes)] in graph X. Expand G_X using Σ_S (z−1)^|S| P(all S survive), then expand the product over the selected primes. **Every term using e_i for only a proper subset of colors cancels between A and B.** Indeed, deleting a missing color breaks the cycle into two identical colored paths and removes the distinction between the straight and twisted seam. A color-respecting relabeling preserves the subset sizes and the local counts for the colors being used. This also proves exact agreement for all cutoffs below the last selected prime.

The only remaining term uses all k colors. Expand Π_i e_i(S) as the number of ways to choose one edge of each color inside S. For an edge selection with endpoint union of size u, summing over supersets S gives (z−1)^u z^(2k−u). Let ε_i mark the sheet on which the selected color-i edge lies. In A an adjacency of selected edges occurs when successive sheet choices coincide, including across the seam. In B the last adjacency instead requires opposite choices. If j is the count of these adjacencies, the endpoint union size is 2k−j, also when the selected edges form a full cycle. Put t=z/(z−1). The weight difference summed over all sheet words is
```
 tr(M^k) − tr(M^k F) = 2(t−1)^k,
 M=[[t,1],[1,t]],   F=[[0,1],[1,0]].
```
Indeed M has eigenvalues t+1,t−1 on the symmetric/antisymmetric sheet states and F has signs +1,−1. Multiply by (z−1)^(2k) and the coefficient product to obtain the exact polynomial identity
```
          G_A(z) − G_B(z) = 2 (z−1)^k / ∏_i(p_i−1).
```
Thus factorial-moment sums at every order except k agree, and at k their difference is 2/∏(p_i−1). In particular the fully guarded fractions differ by 2(−1)^k/∏(p_i−1): the direction changes with parity. Both sides are finite CRT counts, not a count of actual prime patterns.

The seam is a single transposition on two sheets. It vanishes in every proper colored projection, but its trace survives the complete cycle. This provides a higher-order analog of the [marked two-lattice overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and the [Petersen pairing-sheet routing](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-parity-solids-tournament-cube-petersen-routing.md), with the exact finite wheel as the observation. The transfer trace describes periodic compatibility, as in the tree thread, but here the two terms are explicit counts of edge choices, not worst-history influence.
