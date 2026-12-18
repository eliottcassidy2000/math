# Cheap Mersenne rainbow swaps split the packing space into exact components

Let m≥3 be odd, N=2^m−1, and fix a unit doubling clock. Fix the physical start of the step-one edge throughout. An optimal packing is now identified by a permutation of the n=m−1 remaining exponents 1,…,m−1. A move interchanges two **adjacent** entries of this linear order, fixing the endpoints of their two-edge segment. Charge one unit per progression removed and replaced (half the symmetric difference). This is a graph of prescribed two-edge seam moves, not a claim about arbitrary packing trades.

**Result.** With a budget of three replacements per move the exact number of connected components is

    sum_{j=0}^{floor(n/2)} (−1)^j binom(n−j,j) (n−j)! .

For m=3,5,7,9 the numbers are 1, 8, 258, 14,664 respectively, at each fixed physical start. The graph of these adjacent seam moves first becomes connected at budget 2^(m−1)−1. The same construction gives the exact component count at every intermediate budget via a clique-partition formula.

## The exact cost seen in each layer

Use the [cyclic half-open interval version of the all-length inverse](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md), also reconstructed in the [abstract-structures atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/ba166b967b5592f174b52372625f29db1e6a0d46/abstract-concepts/mersenne-rainbow-leave-all-odd-lengths-exact-interval-inverse.md). For each cyclic relabeling, rescale sites by the inverse of the newly named step one. In that chart the corresponding progression layer is a translate of the indicator of odd-index intervals. This translation, from the shifted incidence variable to physical midpoint, is independent of the leave. Each chart uses positive lengths whose sum is N, so the two swapped edges still have the same start and end in that chart.

Two same-color intervals leave that indicator unchanged. With opposite colors and lengths A,B, swapping exchanges exactly min(A,B) selected sites with min(A,B) unselected sites: the changed sites are two disjoint end intervals of that length. For labels a,b and r=(b−a) mod m in {1,…,m−1}, let i be the rotated index of a. If 0≤i<m−r then b has rotated index i+r, so the colors differ iff r is odd, and the smaller length is 2^i. In the other r charts b has index i+r−m, so the colors differ iff r is even, with smaller length 2^(i+r−m). Thus if q is the even member of {r,m−r}, the list of nonzero per-layer replacement counts is exactly 1,2,4,…,2^(q−1), once each. The total 2^q−1 agrees with the [independent adjacent-swap repair calculation](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md).

## What local repairs cannot change

For a given budget, make a graph A on the n exponent labels, joining pairs that can be swapped when adjacent. Let H be its complement. Any packing order orients each edge of H from earlier to later. No legal move can reverse one of these edges, so its orientation is a component invariant.

The invariant is complete. Every acyclic orientation of H extends to an order (a topological sort). Any two orders realizing it are linear extensions of the same reachability poset. To turn one extension into the other, move the desired first entry left across the entries preceding it, then repeat on the suffix. Each crossed pair is incomparable: a comparison in one direction would forbid the source extension, and a comparison in the other would forbid the target. Incomparable pairs are not edges of H, so each crossing is an allowed adjacent swap.

Consequently the component count is the number of acyclic orientations of H, or (−1)^n χ_H(−1) by the chromatic-polynomial evaluation. Equivalently it is

    sum over partitions π into cliques of A of (−1)^(n−|π|) |π|! .

Indeed a proper coloring partitions the labels into independent blocks of H (cliques of A); the distinct blocks then receive distinct colors, contributing the falling factorial of order |π|. Evaluating at −1 gives the formula.

At budget 3 the allowed pairs have q=2, so A is the step-2 cycle of exponent labels mod m with label 0 deleted, namely a path. Its clique partitions are matchings plus unmatched singleton vertices. The j-edge matchings number binom(n−j,j), giving the stated formula. At any budget below 2^(m−1)−1 an exponent pair of cyclic gap 1 remains forbidden, even after removing 0, so its two possible relative orders lie in different components. At the threshold all adjacent swaps are legal and the order graph is connected.

## Checks and cross-topic boundary

Directly painting the cyclic intervals checked 462 individual swaps at odd m from 3 through 13, including the entire multiset of nonzero layer costs. Exhaustive adjacent-move traversal at m=3,5,7,9 checked the component counts (up to 40,320 vertices). These checks are not used in the proof.

The old [Sturmian Collatz ledger](https://github.com/eliottcassidy2000/math/blob/0a4081977975b4a8967b63d67ea43a961e16a37f/00-navigation/PROBLEM-LEDGER.md) likewise replaces an unrestricted change of order by marked adjacent swaps with explicit arithmetic cost (THM-4716). Here the new invariant is the relative order of pairs that no affordable move can cross. This gives a concrete warning for a Collatz or Gilbreath seam construction: an exact local inverse or the existence of all global states need not give connectivity by cheap certified edits. The theorem concerns rainbow packing states, not Collatz descent, actual prime differences, or an absolute shtuka.
