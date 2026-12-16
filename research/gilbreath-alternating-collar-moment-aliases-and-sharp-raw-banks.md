# The alternating collar hides a whole constant-weight slice

The [finite 5·7·11·13 wheel decoder](https://github.com/eliottcassidy2000/math/blob/8cfa3e7d241e24f241c2f49f64181907e62e2031/research/gilbreath-six-twelve-wheel-ternary-checksum-and-sharp-probes.md) separates its surviving fixed-trace fibers with a position checksum modulo 3. That result depends on the short wheel cutoff, not on the Pascal read itself. Before the wheel veto, one exact marked trace leaves a full set of independently variable gap positions. It admits arbitrarily large fibers even when any fixed number of power-sum checksums are exact.

## Exact normal form

Use the [marked collar](https://github.com/eliottcassidy2000/math/blob/e6dd3581c0bf12d3c39f1bcf037396d63549b012/research/gilbreath-inverse-pascal-fixed-trace-wheel-state.md): gap 4, then gaps 6 or 12 encoded as x_i=0 or 1 (i≥1), with x_1=0. The wall bits satisfy z_0=0, b_i=⊕_(j nonzero submask of i) x_j, and z_i=b_i(1−z_(i−1)). Fix the alternating trace z_odd=0, z_even=1, truncating at any length.

Then the exact fiber is
     
    x_1=0;  x_(2j)=1 for every even position;  x_3,x_5,x_7,... freely chosen.

All even b_i must be 1. Binary submasks of an even address are even, so the equations only involve the even x_i. Taking every even x_i=1 satisfies them, since each even address has an odd number of nonempty submasks. The triangular equations then force that choice uniquely. At an odd position after the first, the preceding height-3 bit is 1, so no constraint is left on b_i or on the odd x_i. This proves that the free coordinates are literally raw gaps, not merely a transformed information space.

If m such odd positions occur, and k∈{1,...,m−1} of them are 12, the gap multiset leaves exactly binomial(m,k) possibilities. The two [actual prime collars with identical driver report](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md) belong to the m=3,k=1 slice: their extra 12 is respectively at position 5 or 3. This does not imply that the full slice occurs in consecutive primes.

## Any fixed finite moment bank can miss the gaps

In the free positions 3,5,7,9, choosing extra 12s at {3,9} or {5,7} gives the same trace, multiset, and exact first position moment. The two words are 122212122 and 121222221. More generally, for each d≥0, partition a block of 2^(d+1) consecutive free positions by the parity of the binary digit sum of their within-block indices. Each part has the same power sums through degree d. Indeed their signed polynomial is ∏_(j=0)^d(1−t^(2^j)), which vanishes to order d+1 at t=1 and therefore annihilates all these moments. The actual positions are an affine image of the block indices, so the moment equality persists. Make the choice independently in any number of disjoint blocks. This gives 2^floor(m/2^(d+1)) distinct words with the same trace and exact moments of every order ≤d.

More generally, across the full m-dimensional free bank there are only polynomially many signatures for fixed d: the product over j=0,...,d of O(m^(j+1)) possible moment values. Thus some moment fiber retains m−O_d(log m) bits of ambiguity. This does not conflict with the finite ternary checksum: the short unscaled wheel removes most of these possible tapes before one asks a readout question.

If one allows the whole capped tape and odd anchor to be scaled by an odd factor Q, the same construction survives every prime divisor of Q on the endpoint wheel: all offsets are zero there, and one starts in a unit class. The wall heights become Q and 3Q. This scaling is a wheel construction and not a way to realize an arbitrary specified gap vector in actual primes.

## Exact raw-read budgets in the slice

In the interior constant-weight slice, clean fixed and adaptive reconstruction both need m−1 raw gap bits. A fixed bank missing two positions cannot distinguish swapping a 12 and a 6 there. For feedback an adversary can leave one needed 12 and one needed 6 to be assigned at the final two unread positions: after m−2 reads answer with k−1 extra 12s and m−k−1 extra 6s. Reading any m−1 positions suffices.

With one false raw report and independent copies of a reading available, the **fixed** minimum is 2m−1. If position i is read t_i times, every pair (i,j) must satisfy t_i+t_j≥3 because two admissible words can differ in precisely those two bits. These inequalities also suffice, since the actual code then has distance at least three. Their minimum is attained by one single copy and double copies everywhere else. To see minimality, if the least multiplicity is one all others are at least two; if it is zero, all others are at least three; and if every multiplicity is at least two the bound is immediate. Without rereads, one error cannot be corrected by raw bits alone, even with the whole fixed bank. No sharp adaptive one-error count is claimed here.

This is a symbolic, strictly positive collar theorem, not an estimate on the leading Gilbreath wall or a claim that the unscaled long words pass the full wheel.
