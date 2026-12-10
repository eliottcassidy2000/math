# Unequal blocks have an exact mod-two rank and a sharp seat-repair cost

December 10, 2026. The [balanced all-arity block theorem](tournament_balanced_block_full_smith_all_arities_20261210.md) says equal odd blocks cancel every binary carry and equal even blocks do not. When sizes differ, the number of odd blocks controls the exact deficit. This gives a sharp answer to how many seats must move to eliminate all integral defects of an even balanced protocol.

Take \(r+1\) prescribed positive block sizes \(a_1,\ldots,a_{r+1}\) on \(n\) labels with \(n\ge2r\). Read the exterior product of any \(r\) blocks, allowing any choice of the omitted block. Let \(o\) be the number of odd sizes and \(d=r-\min(o,r)\). Then the mod-two dimension of the span of all reads is
\[
 \binom nr-\binom n{d-1},
\]
with \(\binom n{-1}=0\). It is full exactly when at least \(r\) sizes are odd. Its actual mod-two image is the span of the \(d\)-swap cubes on the \(r\)-subset slice (each cube fixes \(r-d\) singleton fillers). Thus it depends only on \(d\) and these spans nest as \(d\) varies. If all sizes are at least 2, the odd-primary part of the full integral quotient is
\[
 (\mathbb Z/g_{\rm odd})^{\binom{n-1}{r-1}},
 \qquad g=\gcd(a_1,\ldots,a_{r+1}).
\]

## Exact binary span from local replacements

For any fixed choice of monitored blocks, replace an odd block indicator by a singleton, and an even block indicator by a pair difference, over \(\mathbb F_2\). These are genuine span operations: hold the other factors fixed and use a free pool of size \(a_i+1\) containing the desired new labels. An omitted block has at least one seat, and earlier replacements only freed more seats, so each pool fits separately. The size-\(a_i\) indicators on that pool span the singleton space if \(a_i\) is odd, by the invertible complement matrix \(J-I\) on an even pool. For even \(a_i\), their differences generate every pair difference by comparing two subsets that differ at the named pair. Inducting over the monitored blocks shows that all cubes of the indicated dimension occur.

Conversely, an odd indicator is the sum of its singleton coordinates, and each even indicator is a sum of pair differences after matching its own labels into pairs. Wedging these expansions gives only such cubes. Omitting a block to monitor as many odd sizes as possible gives dimension \(d\); omitting a different block gives dimension at least \(d\) and hence a subspace, since one can split a higher cube into lower cubes by fixing the other pair choices.

For the cube dimension use the [symmetric-chain argument of the scaled-cube theorem](tournament_all_order_divided_contraction_smith_and_pascal_gluing_20261210.md), now on all \(n\) labels, not anchored ones. The chains with at least \(d\) matched pairs give distinct leading \(r\)-subsets of cubes, so the span has dimension at least \(\binom nr-\binom n{d-1}\). Conversely, indicator functions of containing sets of sizes at most \(d-1\) all annihilate these \(d\)-cubes by cancellation on one free pair. Their joint span has dimension \(\binom n{d-1}\), using the integral Wilson–Bier basis in the cited note: each standard index of size \(i\le d-1\) is read already at level \(i\). This proves the exact rank. For \(d=0\), the cubes are individual coordinates.

## Odd primes and the cost of moving seats

When every size is at least 2, the path-swaps used in the balanced proof work unchanged, giving the entire disjoint \(r\)-swap lattice inside the pure root sector. For each particular block \(i\), include it among the monitored blocks and hold it fixed; take \(r-1\) mixed path swaps through the remaining blocks. After applying the boundary contraction the fixed block contributes its size \(a_i\), while every difference factor has coordinate sum zero. Hence the boundary image contains \(a_iD_{r-1}\) for each \(i\), and therefore contains \(gD_{r-1}\). Any read has boundary divisible by \(g\), by the formula for contraction by the coordinate sum. Both root swap quotients are 2-primary, so over odd primes the two bounds agree and give the stated odd-primary quotient.

Start now from \((k,\ldots,k)\) with even \(k\ge4\). One seat transfer changes the parity of at most two blocks. With fewer than \(\lceil r/2\rceil\) transfers every adjusted size family still has fewer than \(r\) odd blocks, even if one combines arbitrarily many such families: their binary cube spans are nested and all lie in the same proper one-swap span. Thus no collection within that radius repairs the binary loss. On the other hand make \(\lceil r/2\rceil\) transfers between pairwise distinct donor and recipient blocks. This gives \(k-1\) and \(k+1\) on the changed blocks and leaves the others alone. There are at least \(r\) odd blocks and all sizes remain at least 2, while the gcd is 1 (since the odd integers \(k-1,k+1\) differ by 2). This single additional size family has full mod-two rank and no odd-primary defect; because the integer span has full rank, it is the entire exterior lattice. The exact repair cost is therefore \(\lceil r/2\rceil\) moved seats, not one seat in all arities.
