# One lifting kernel for the next dyadic denominator

**Theorem.** Fix an arbitrary nonempty bank S of k old sheet primes. Add any nonempty set L of larger primes, let r=min L, and normalize by the full bank's H. There is a formal nonnegative series K_S, depending only on S, such that the entire oriented spectrum of costs with **reduced denominator exactly 2^k** below 2r is
```
K_S(z) · Σ_{v∈L} z^v      (truncate at exponent 2r).
```
In this window no denominator exceeds 2^k. In particular there is a finite, effectively computable constant d_S such that, for every r>d_S, the first cost outside denominator dividing 2^(k−1) is r+d_S, with the same multiplicity independently of r and of every additional large sheet. This generalizes the stabilized [eighth threshold for banks beginning 2,3,5](https://github.com/eliottcassidy2000/math/blob/1f42ffdccc2a570ef4db251debd9ad64827517ec/research/mixed_prime_first_eighth_banks_minimum_two_three_five_erdos_20261214.md). The small fourth prime 7 from that theorem lies outside the general below-2r window and still needs its separate check.

## Why the large sheets do not interact in this window

Use the [normalized b-block norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). A high large direction v costs at least b·v and must therefore be in b=1: b≥2 would already cost ≥2r. Any cell high in two large directions u<v would cost at least uv by the [fourfold balancing bound](https://github.com/eliottcassidy2000/math/blob/5d8295a31f6a61da88decb1abd6cbee5a6e0e22a/research/mixed_prime_first_fraction_universal_two_smallest_sheets_20261214.md). This is above the budget. Without such a cell, two individually high large directions would still cost ≥u+v≥2r: the first v-prefix must carry the high u-slice by cancellation, and the last v-prefix pays the highest v-slice separately. Hence at most one large axis is high anywhere.

If none is high, strip all large binary factors; all remaining costs have denominator dividing 2^(k−1), by the parity of the sitewise norm. If v is the one high large axis, strip every other large axis. The cost budget is then strictly below 2v. The high slice is forced to be vB, with B one of the two orientations of the old unit binary cube. In particular no site in that slice can be high on any old sheet p, since that would cost at least pv≥2v. The entire b=1 block is (A,−A−vB,vB) for a legal old b=1 array A.

## The universal one-variable kernel

Write U(A) for old raw mass, C(A) for old exact cost. The [exact insertion-discount theorem](https://github.com/eliottcassidy2000/math/blob/4247556ef8c996588d34171d56b9265ea1fd3cc7/research/mixed_prime_insertion_exact_discount_law_below_twice_prime_20261214.md) shows that the block in question costs v+g_S(A,B), with
```
g_S(A,B)=C(A)−Δ_B(A) ≥ U(A).
```
The formula for g only sees the old array and the signs on its old binary cube. It is valid here because the raw-prefix bill gives U(A)≤g<2r−v≤v. Conversely any candidate with v+g<2r satisfies that inequality, so the formula constructs the legal finite trade with the claimed cost. There is no v-dependent side condition to keep in this window.

External blocks have cost <r and no high large coordinate (indeed none can be nonzero at b≥r). They are exactly the old b≥2 arrays with the same cost, with their forced alternating large factors. They have denominators dividing 2^(k−1). Thus adding them can neither create nor cancel an odd numerator on the denominator-2^k lattice. Define
```
G_S(z) = Σ_{A,B : 2^k g_S(A,B) odd} z^g_S(A,B),
E_S(z) = ordinary oriented series on the old b≥2 blocks,
K_S(z) = G_S(z) E_S(z).
```
The condition only uses the old arrays. Their number under a bounded g is finite by the bounded-core theorem and g≥U; likewise for E_S under a bounded degree. All configurations in the truncated product are realized. Conversely each full-denominator configuration determines its unique high large axis, A,B, and the external blocks. This proves the series identity, not just the first threshold or its multiplicity.

## Finite certification and a filtered inverse

The series G_S is nonzero. To obtain a finite search bound, use the [same-sign singleton star](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md) for S plus a sufficiently large prime v. Take center c=1 if k+1 is even and c=p₂+1 if k+1 is odd, where p₂ is the second-smallest prime of S. In the even case the positive-residual count is odd. In the odd case the residuals p₁ and p₂ occur respectively k and k−1 times; raising c just past p₂ gives an odd loss numerator. Thus the full denominator is attained, at cost at most v+Σ_{p∈S}p+c. For v above that constant the witness lies in the forced-slice window. Hence
```
d_S = min support(G_S) ≤ Σ_{p∈S} p + c.
```
A single old-bank finite search with raw bound Σp+c certifies d_S and its exact multiplicity for every sufficiently large inserted prime. External blocks do not affect the first term because their constant coefficient is one and other coefficients have positive degree.

With S known, this also gives an inverse from **only this denominator layer**. The first such cost gives r after subtracting d_S. Formal triangular division by the known K_S then recovers all added primes v<2r−d_S. This is separate from the [full-spectrum inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/93b82775eef11552842753c363161bbe2c0cdfae/abstract-concepts/mixed-prime-sheet-bank-inverse-spectrum-cutoff.md): the lower denominator layers are never needed.

This is a lifting and counting result for finite cycle-type collisions, not a claim about the unrestricted Erdős #600 gap.
