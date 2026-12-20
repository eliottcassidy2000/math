# Only a bounded boundary correction survives in long zero-entrance overlap words

Suppose the shared word contains L blocks of one stride, with alphabet size A≥2, and the marked entrance is all zero. For a uniformly sampled shared word let D_L be its undirected shift distance from that entrance. The short zero-run formula in [Riemann's distance calculation](https://github.com/eliottcassidy2000/math/blob/5d870d57abdbf00efd6093719c61cee00e7a0881/research/riemann-gilbreath-zero-entrance-shift-distance.md) shows that L−D_L has a limiting distribution determined by the two boundaries, not the longest zero run in the bulk.

For an iid one-sided word over A symbols, let R_j count its consecutive zero run starting at position j≥0 (zero if the symbol there is nonzero), and put X=max_(j≥0)(R_j−j)_+. Then

    L−D_L →_law max(X₁,X₂), with X₁,X₂ independent copies of X,
    E[D_L] = L − c_A + o(1),   c_A = E max(X₁,X₂).

The convergence of means is exponentially fast up to a polynomial factor in L. The constant is finite, positive, and c_A=2/A+O(A^−2). Thus the exact first-order convex-hull balance coefficient at a reversal-fixed zero entrance, [half the mean distance](https://github.com/eliottcassidy2000/math/blob/526780b429d6e33c9948ea1c155d3e1ab579a1cd/research/erdos-gilbreath-overlap-discounted-flow-obstruction.md#exact-first-order-constant-in-the-convex-hull-for-palindromic-starts), is L/2−c_A/2+o(1).

## Proof

A zero interval of length r with l blocks before it and h blocks after it has shift cost l+h+min(l,h); taking the best interval, or shifting all L positions away, gives the cited distance formula. Its improvement over L is r−min(l,h). Maximizing this is the same as taking the maximum of the left-to-right statistic max_j(R_j−j)_+ on the finite word and its reflected copy. This identification also covers the all-nonzero word (improvement zero).

The probability that an interval starting j contributes at least t≥1 to the left statistic is A^(−j−t) under the iid word, and never larger for a truncated word. Therefore

    A^−t ≤ P(X≥t) ≤ A^−t/(1−A^−1).

For two independent boundary words, the first lower bound just tests the leading zero runs; for the upper bound use the displayed union bound. At t=1 the contribution from starts j≥1 is O(A^−2), and the sum over t≥2 is also O(A^−2). This gives c_A=2/A+O(A^−2).

For convergence couple the first and last floor(L/2) blocks to independent one-sided words, ignoring a possible central block. A candidate beginning past floor(L/4) has probability O(A^−floor(L/4)) of giving a positive improvement. Starting earlier but reaching across the midpoint requires a run of at least floor(L/4)−1, again with probability O(L A^−floor(L/4)). These bounds apply on either side to finite and infinite words. Off their union, the contributions of both boundary words agree exactly. The tail estimate above then gives convergence of means and a uniform second-moment bound; truncating at L costs only a geometric tail. No probabilistic law for actual prime colors is involved: the random word here is the **uniform reference target** in the distance bound.

## A simultaneous geometric-weight scale

For the [finite-ratio all-layer obstruction](https://github.com/eliottcassidy2000/math/blob/905c4bb172f869c517ef097d5e4ab5c4e79523ee/research/nemenyi-gilbreath-discounted-overlap-all-distance-layers.md), take q=exp(−τ/L), τ>0 fixed. The uniform target now gives E[q^D_L]=e^−τ(1+τ c_A/L+o(1/L)). Expand the exponential using the uniform second-moment and geometric-tail bounds. In particular the TV lower bound has limit (1−e^−τ)/2, even though q tends to one as the overlap length increases. This is a statement about the obstruction bound, not an assertion of exact finite-ratio attainment.

## Exact computation of the boundary constant

Write r=1/A and F(t)=P(X<t) for integers t≥1. Condition on the first nonzero symbol: if its index is j≥t, the initial run already fails. If j<t, the remaining independent word starts at j+1, so its boundary score must be less than t+j+1. Hence

    F(t) = (1−r) Σ_(j=0..t−1) r^j F(t+j+1),
    c_A = Σ_(t≥1) (1−F(t)^2).

The recurrence is triangular when computed *downward* from a large cutoff T. Set F(u)=1 for u>T, and compute F(T),…,F(1). Every resulting error in F(t) is at most r^(T+1)/(1−r): this bounds the terminal error by the earlier union bound, and all recursion weights have sum less than one. Truncating the constant's sum at T then gives total error at most

    2T r^(T+1)/(1−r) + 2r^(T+1)/(1−r)^2.

This is an exact error budget for rational calculation, independent of a numerical graph census. Floating evaluation at T=60 gives c_2≈2.19970653185, c_4≈0.72360045839 and c_8≈0.30091795048. A second-order alphabet check follows by recording whether site 0 is zero and whether sites 1 and 2 start the next admissible run: P(X≥1)=r+r²+O(r³), P(X≥2)=r²+O(r³) and the higher tail is O(r³). Thus c_A=2/A+3/A²+O(A^−3).
