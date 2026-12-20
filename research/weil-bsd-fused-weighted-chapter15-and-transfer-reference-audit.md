# Fused weighted budget in Chapter 15 and a cross-reference check

This combines the [fused ordinary-model block certificate](https://github.com/eliottcassidy2000/math/blob/454fcaa16982cbea5543211d067387c8136446a8/research/heraclitus-bsd-ch15-fused-kernel-certificate-one-precision-charge.md) with the [weighted net slope optimization](https://github.com/eliottcassidy2000/math/blob/aeb0e53353a08e3b22fb6ead472cc904cac80177/research/weil-bsd-chapter15-optimized-net-slope-credit.md). Compared with the two-stage test, reduction precision is paid once. The ordinary ideal calculation is unconditional; the arithmetic slope interpretation below is conditional on the manuscript's comparison, exactness and transfer machinery.

## The weighted fused cut

In local frames write Φ_q ∈ (q,f,u₀,v₀^q), where f is the bracket and u₀,v₀ are the two diagonals. The bracket and diagonal powers in [Lemma 15.7](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61664-L61703) are 0.03nK, e_nK, e_(qn)K. The local reduction precision is ceil(ρK). Put
```
δ_q = 0.03n+e_n+e_(qn)/q,   y=0.05n .
```
The manuscript's displayed inequality gives δ_q+ρ<y. Thus δ=y−ρ is a uniform upper envelope, with δ>ρ because ρ<0.02n. One may substitute a smaller uniform envelope if separately certified, provided it remains ≥ρ.

Consider an auxiliary weighted simplex with intercepts U≈u h/q, V≈v h/q, where 0<u≤v<1. In a block of M_q shortenings its power expansion has a/U+b/V≥M_q K/(2h) for every q^a Φ_q^b term. Expand Φ directly by its four generators **before** reducing. If c of the b factors are q, an escaping summand must have a+c<ρK up to the stated integer ceiling (survival is a+c≤ceil(ρK)−1), and b−c<δK up to bounded exponent rounding (evading all three other thresholds). Therefore
```
a/u+b/v ≤ K(ρ/u+δ/v) + c(1/v−1/u) + O(1)
         ≤ K(ρ/u+δ/v)+O(1).
```
The cost of shifting a factor into q is counted only once. Taking M_q just above 2q(ρ/u+δ/v), with rounded-up intercepts and one extra step if needed, gives membership of the **whole block multiplier** in the sum of the bracket and diagonal ideals modulo q^ceil(ρK). Integral powers are taken along the usual cofinal stages. The ceiling and extra step together change only a convergent reciprocal-square rounding term in the prime sum.

The ordinary Koszul comparison uses the same three powers of divisors, in the same ambient section bundle. The source of multiplication by the full block has z-width reduced by M_q. For the finitely many selected q, both the ampleness checks on the ambient Koszul terms and positivity of the reduced source width hold when the third width is large enough. The local condition therefore gives the same ordinary kernel inclusion by duality, without first making the intermediate Φ_q-power map. This is not by itself an assertion about the arithmetic model's reduced subbundles.

## What the companion citation appears to mean

The point-extraction paragraph cites Proposition I.9.14 for transferring such inclusions. In the [companion at the pinned release source](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L44588-L44622), the statement matching that use is **Proposition 9.7, “Ranks and slopes in mixed families,”** together with the preceding construction (9.19) for integral transformations by ordinary multipliers. Its proof expressly tests an inclusion U⊆V by comparing the ordinary lengths of U∩V and U. In contrast, the companion's Proposition 9.14 is **“Transport at a prime,”** about phase projections across a Frobenius crossing. The same discrepancy is present in the December 19 source tree at 82134501. This looks like a cross-reference mismatch, not evidence by itself of a missing proof.

For the fused block the proposed diagram has the three divisor multipliers and the full block multiplier, all from the same ambient marker object under the dual convention. Their targets have the appropriate reduced marker widths and retain the same mixed and auxiliary blocks. At q the multipliers are integral and their finite-place budgets trivial. Thus the ordinary assertion to test with (9.19) and Proposition 9.7 is equality of lengths of the triple kernel with and without intersection with the full-block kernel. The original tensor exactness and saturated endpoint arguments are then still needed to turn that inclusion into the ≥98% bound on the successive arithmetic cut. This identifies the candidate transfer rule precisely; it does not independently validate that rule or the manuscript's construction of its mixed families.

## Net budget with that transfer

The same leading height cost per reciprocal-prime weight is uv/4. The fused local credit is τρ/[2(ρ/u+δ/v)], where τ=0.98. Since δ>ρ, the balanced choice at fixed product uv lies in the required u≤v region. Optimizing the scale gives
```
u=τρ/(2δ),  v=τ/2,
maximum net coefficient = τ²ρ/(16δ).
```
At δ=y−ρ this is larger than the two-stage coefficient by the factor y/(y−ρ), while preserving the 49% leading degree use. The two claims must remain separate: the local fused weighted ideal and its degree-cost calculation are unconditional; the improvement to the arithmetic slope inequality is contingent on the comparison and saturation just identified. Neither calculation verifies the global BSD rank proof.

The archive parallels are the one-charge integral jet count, a named same-source block diagram, and keeping the loss estimate separate from the product geometry. Here the second distinction is useful enough to locate a specific misnumbered reference rather than equate a Frobenius phase readout with a kernel inclusion.
