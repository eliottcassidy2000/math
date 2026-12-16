# A single midpoint sign fills the entire dyadic interior quotient

The [simultaneous invisible-toggle theorem](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) gives the full interior span when combining several signed references. In fact **one negative gate is enough at every dyadic width P≥8**, and zero are not enough. Use the reference with gate (P/2,0) negative and all other gates positive. At this fixed reference, all 2^(P−3) even interior masks are attained by simultaneous mod-four-invisible toggles at the next digit.

## Proof by doubling

Write P=2H. A gate (u,i) with even unsigned downstream path count has parity mask z^i(1+z)^u, multiplied by the activation bit. Compared with the positive reference, a unique negative gate (H,0) flips that bit precisely when u<H and i is a submask of H−u. This is the single boundary Lucas test in the linked theorem.

At P=8 the exact masks in the linked computation span the five-dimensional interior. For P≥16, the even source positions 2,4,...,P−4 support a copy of the whole even interior space of width H. Indeed lift (u,i) at width H to (2u,2i). The downstream binomial at width P has complementary arguments doubled with one spare low bit; the binary carry count is unchanged. The boundary Lucas test is also unchanged after dividing both arguments by two. Finally the parity polynomial just has its source indices doubled. Thus induction supplies the even differences on this interior even block.

For odd positions use (2u,2i+1) instead. The carry count is still unchanged, since the two added low bits are now 1 and 0 rather than 0 and 1. The midpoint sign cannot affect these gates because H−2u is even. Hence the [positive slice law](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md) supplies all within-slice even differences on odd source indices (write 2i+1 and use the Hamming weight of i). No gate is needed for a singleton slice.

Attach these pieces using u=1. For any odd i in the interior of this gate layer, the binomial downstream has positive carry count. That count is exactly one iff i is 1 modulo 4: the first carry must stop at bit 1. The midpoint Lucas test flips activation precisely when i<H. Consequently:
* For every Hamming weight from 2 through log₂(P)−2, choose i=H+1+4t, with 0≤t<H/4 and Hamming weight of t two less than the desired weight. The gate is active and {i,i+1} connects its odd slice to the even block 2,...,P−4. The only i of this form that would reach P−2 has the next higher Hamming weight.
* The odd slice of weight log₂(P)−1 instead connects through i=H−1. Its carry count is at least two, and the midpoint flip activates {H−1,H}.
* The last interior even position P−2 connects through i=P−3, an active high-half 1-mod-4 gate.

The only remaining interior point is 1. Gate (3,1) has unsigned downstream count P−4, divisible by four, and the midpoint test flips activation since H−3 is odd. Its mask is {1,2,3,4}; the other three points are already in the main block. Taking an even pair among those three leaves an edge from 1 into that block. Thus we have the even subspace on the entire interior. No mask touches either outer source or has odd total parity, so the rank is exactly P−3. By the simultaneous theorem this span is attainable with subsets of gates, not merely formal combinations. Zero negative signs would leave only the Hamming-slice span, which is strictly smaller for P≥8.

**Scope:** This is a marked reference transport, not a realizable prime-gap sign pattern or a proof of Gilbreath. It sharpens the distinction between the all-positive Rule 90 lift and a single marked downstream comparison.
