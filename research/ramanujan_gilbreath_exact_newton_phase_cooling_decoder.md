# Exact Newton-phase decoder for a bounded-gap cooling block

The [dyadic lane block certificate](https://github.com/eliottcassidy2000/math/blob/794b058e9efbc974a254e5b43dd6578f17a1bda4/research/ramanujan_gilbreath_binary_tail_dyadic_phase_lane_block_certificate.md) rounded the future edge order k up to a power of two. The lanes then had independently unknown phases. The phases actually form a smaller Newton code; its minimum possible number of occupied positions on any interval is computable exactly. On the prefix ending at 84,047 this improves the 72-gap cap certificate from 66 to **69 appends**, and on the prefix ending at 38,873 from 37 to **38**. The main gain is an exact optimization over all linear phases rather than independent lane bounds.

## Recover the exact code

Use the aligned edge parities y_k and the identity Δ^k y_k=y_0. In an interval [A,T] of old addresses, impose every equation supported entirely inside the interval. For k≥1 compute a particular solution d by setting its first k bits to zero and then solving each equation for its newest bit (whose coefficient is 1). The other coefficients are the nonzero submasks of k. Every solution is d plus a homogeneous solution.

Set Q to the smallest power of two at least k. A homogeneous solution has period dividing Q, since Δ^Q=1+shift^Q, and its initial phase block of length Q lies in the binary span of numerical Newton masks <k. Conversely every such phase gives a homogeneous sequence, since each mask is the periodic Newton basis function binom(t,mask) mod 2, and backward and forward differences have the same kernel. Equivalently both spaces have dimension k, using the k freely chosen first bits. The same description covers intervals shorter than Q by charging no cost to unobserved lanes.

For each phase position q mod Q, record the cost c_q(0) or c_q(1) as the number of ones contributed by that lane after adding the particular solution. The minimum possible occupied count is the minimum cost of a phase in the code. This is a close cousin of the [weighted minimum-subword circuit](https://github.com/eliottcassidy2000/math/blob/94265ddfeb5a9fd8a3f2848f91bdd1f9b977f5d9/research/ramanujan_gilbreath_weighted_newton_minimum_subword_circuit.md), but the target is the entire prefix code, not just its minimum words.

## Linear-size min-plus recursion

For a code at length Q and dimension k, put m=Q/2. At k=0 only the zero word is allowed; at k=Q coordinates are free. Otherwise:
- If k≤m, corresponding bits of the two halves must be equal. Add their costs componentwise and recurse with k.
- If k>m, the XOR of corresponding bits belongs to the length-m code of dimension k−m. The first-half bits themselves are entirely free because every monomial of mask <m is permitted. For each desired XOR b, take the cheaper of the two pairs with that XOR, and recurse on these costs with k−m.

The transfer has O(Q) arithmetic operations. For each future append, find the first interval endpoint at which this exact minimum reaches H−1, and cool the next half-edge there as before. The result is exact for the linear parity constraints on that interval, not necessarily for the more restricted set of physically realizable future edges. The first feasible endpoint can be binary-searched because minimum occupancy is monotone as the interval grows.

On the two prime fixtures with full gap caps 72 and 128, the numbers of certified arbitrary appends are respectively (38,25) at 38,873 and (69,46) at 84,047. Their corresponding actual maximum gaps are (32,32) and (40,36). Direct enumeration of all initial phases matched the decoder on 2,960 intervals with k≤8 and length≤37. The prime starting edges were generated with exact streamed differences.

## What fair synthetic tails would buy

This does not presume that the prime-derived tails are random. In the separate model of a length-M binary suffix with independent fair bits, fix a start A and k chosen initial phases. Each of the next u solution bits is independently fair because the recurrence is triangular in the fresh y_0 entries. For u≥4(H−1), the chance of fewer than H−1 ones there is at most exp(−u/16) by the binomial lower-tail bound. Union over the 2^k phases, all M possible starts, and k<K. In particular, choosing
```
u_k ≥ max(4(H−1), 16[k log 2 + log(MK/ε)])
```
suffices simultaneously with failure probability at most ε. If the old suffix fits disjoint intervals of lengths k+ceil(u_k) for k=0,…,K−1, it certifies those K bounded future gaps. The total sufficient length in this synthetic model is O(KH+K²+K log(MK/ε)); this suggests which long-range parity constraints matter, and is **not** an actual-prime probability model or a proof at the wall.
