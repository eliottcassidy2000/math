# The exact two-start address optimizer at the second-to-last borrow layer

At depth N=2^k, k≥2, and at modulus 2^k, the uniquely cheapest two starts up to translation are adjacent through depth 128 and separated by one skipped start from depth 256 onward. This concerns distinct formal carry addresses, not their summed bit budget. It completes the [gap-two counterexample](./gilbreath_narrow_scattered_address_layer_counterexample_20261215.md) by comparing **every** possible gap.

Write M=N/4. The special high even rows u=N/2+2m, 0≤m<M, have holes precisely at 2j+1 with 0≤j<M and j containing all bits of m; all other rows are full. This is the same all-lower-bits borrow condition as in the preceding note. Let D(d) be the address count for {0,d} minus that for {0,1}. For 1≤d≤N/2 and a=floor(d/2),
```
D(d) = (d−1)N − d(d−1)/2 − 2 F(a) − [d even] K(a),
F(a) = sum_(0≤j<a) 2^popcount(j),
K(a) = sum_(a≤j<M) 2^popcount(j & (j−a)).
```
The first terms are the excess for full intervals: in row u, its two translated hulls grow by min(d,u+1)−1 instead of one. In a special row and at these gaps, the left single-copy band loses precisely its original holes with j<a. Across rows, each such j pays 2^popcount(j), giving F(a).

In the right single-copy band, an original hole j is rendered at x=2j+1+d>u exactly when j≥M+m−a. Put r=M−1−j. The containment condition on j says m & r=0, and the inequality says m+r≤a−1. For any t=m+r<a, each binary digit in t can be assigned to either m or r, giving exactly 2^popcount(t) pairs. This gives a second F(a). Finally in the double-copy region, both translations can have a hole only for even d; a common odd address at 2j+1 corresponds to j and j−a both containing m. Summing over m yields K(a). These three sets of holes are disjoint.

## All gaps

Reflect j to M−1−j. This makes the supermask rows submask rows and turns K(a) into the aggregate zero-borrow two-start overlap at gap a on depth M. By the [mod-4 interval minimization](https://github.com/eliottcassidy2000/math/blob/e1824508aab3b11f65c3f27ab981d95ac7c295ef/research/nemenyi_gilbreath_consecutive_outputs_uniquely_minimize_mod4_carry_bank_20261215.md), K(a)≤K(1) for positive a (also trivial for M=1). Since 2^popcount(j)≤j+1, we have F(a)≤a(a+1)/2. Thus for a≥2 and 2a≤N/2,

    D(2a)−D(2) ≥ (a−1)(2N−3(a+1)) > 0.

Every odd d=2a+1≥3 in the formula range costs more than 2a: its full-hull excess increases by N−2a, and it no longer saves K(a). For d>N/2, full-hull excess is nondecreasing and strictly exceeds its value at N/2; the holes removed are at most twice the total holes per copy, namely 2·3^(k−2). At d=N/2 this upper bound is attained by the two single-copy bands, since F(M)=3^(k−2) and K(M)=0. So d>N/2 is strictly worse than d=N/2, including the N=4 endpoint. The entire competition is therefore d=1 versus d=2. The exact difference D(2)=(2^(k+1)−5−3^(k−2))/2 is positive for k≤7, negative for k≥8, and never zero in that range. Independently enumerated gaps through N+3 for k=2,…,8 and checked the closed formula against direct hole masks.

The [overlapping hole atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/scattered-reads-can-overlap-borrow-holes.md) now has a sharp address-only phase transition, not merely one passing counterexample. The prime input and signed-fold feasibility are unchanged. It remains a separate problem whether two starts are always adjacent for the cumulative bit objective.
