# Mixed one-outlier phases for arbitrary odd moduli of size exp(c√L)

December 10, 2026. The [rare reset](one_outlier_growing_odd_part_mixed_phase_20261210.md) charged the order of 2 in its probability, and the [short swap](chan_pak_growing_odd_phase_order_of_two_short_swap_20261210.md) paid it only in length. We can remove this order entirely. Instead of finding a switch that leaves the future state unchanged, compare two copies and take consecutive differences of the cross-interactions. This cancels the entire past exactly and handles the remaining future in reverse-triangular order.

**Theorem.** Fix arbitrary ends of a normalized one-outlier word, with L consecutive independent fair bits between them. There is an absolute c₀>0 such that for every odd q with log(q+2)≤c₀√L, the law of H modulo 2^k q tends to uniform on its odd classes in total variation for k≤(1/2−ε)L; every odd class has relative error tending to zero for k≤(1/3−ε)L. The errors are O_ε(exp(−c_ε L/log(q+2))). In particular, there is no restriction on ord_q(2) or on the prime factors of q. These are laws for presentations, not coverage of the exact integers.

## Low dyadic order: the two-reading filter

Set Y=(H−1)/2. By the [one-outlier register](https://github.com/eliottcassidy2000/math/commit/a8a5c8278377717c5fc630ab26940c76dd05dea4), Y is a multiaffine quadratic polynomial in the bits, with cross coefficient C(d) at distance d given by
    C(1)=−1,   C(d)=−2^(d−2) for d≥2.
Fix a nonprincipal character of Y with effective dyadic order 2^j and odd order q₀|q. Write its angle per integer as θ=t/2^j+u/q₀, with u a unit if q₀>1 and t odd if j>0. An order-one component contributes zero.

Suppose q₀>3. Partition the free word into packets, each consisting in this order of w=ceil(log₂ q₀)+2 consecutive B-bits, j+2 guard bits, one A-bit, and j+2 guard bits. Condition on the guards and leftover bits. Every A–B distance is at least j+3, so all their dyadic cross-interactions vanish. Writing F for the character expectation, Cauchy–Schwarz in the B-variables, followed by two independent copies of the A-variables and averaging the B-bits, gives
    |F|² ≤ E_(A,A') ∏_(b∈B) |cos(π v_b)|,
    v_b=θ Σ_i C(|a_i−b|) Δ_i,   Δ_i=A_i−A'_i.
This identity for the cross phase is exact: pure A terms have modulus one and pure B terms cancel under the difference.

For adjacent B-bits at b and b+1 in packet i, use 2v_b−v_(b+1). The entire contribution from A-indices before b is zero because the cross coefficient doubles to the right. The remaining phase is
    2v_b−v_(b+1) ≡ −(3u/q₀) Σ_(h≥i) 2^(a_h−b−3)Δ_h  (mod 1).
As b runs from right to left through the w−1 available pairs, this angle doubles successively. Conditional on all Δ_h for h>i, its initial odd-modulus numerator is nonzero with probability at least 1/2: after removing the unit power of 2 and u, the coefficient of Δ_i is 3, nonzero modulo q₀, and 3·(−1),0,3·1 are distinct for odd q₀>3. Starting at any nonzero residue of q₀, some member of a chain of ceil(log₂ q₀)+1 doublings has distance at least 1/4 from the nearest integer (until the distance reaches 1/4 it doubles). At that pair, at least one of v_b and v_(b+1) has distance at least 1/12. Thus the product of the packet's cosines is bounded by κ=cos(π/12)<1 when the initial numerator is nonzero, and by 1 otherwise. Crucially, this majorant depends only on Δ_i,Δ_(i+1),… . Integrate Δ_1 first, then in increasing order. Each packet costs at most (1+κ)/2. This proves
    |F| ≤ exp(−c floor(L/(ceil(log₂ q₀)+2j+7))).

For q₀=1 or 3 and bounded j there is a fixed-packet replacement that also handles the adjacency exception. Use ABBB plus one conditioned guard, in each packet. For the three readings v₁,v₂,v₃ in order, take 2v₁−5v₂+2v₃. The polynomial 2−5X+2X² vanishes at 2 and 1/2, so every other A-bit cancels exactly; for the packet's own A-bit the three coefficients are −1,−1,−2, and the result is −θΔ_i. The same cosine and Cauchy bound now gives exp(−cL) for nonprincipal characters in a fixed bounded range of j, since ||θ|| is bounded below there. This replaces the geometric-part degeneracy modulo 3 without relying on any order or reset.

## Reassemble the frequencies and the short-score law

Use J=ceil(32 log₂(q₀+2)) per effective odd order. When j<J, the packet length is O(log(q₀+2)). There are at most O(q(q+2)^32) such low frequencies over all effective orders, by summing the available dyadic readings for each odd character. Their total absolute mass is
    ≪ (q+2)^33 exp(−c L/log(q+2)),
which is ≪ exp(−c' L/log(q+2)) by taking c₀ small enough.

Above J the [odd-summary / dyadic Fourier argument](one_outlier_growing_odd_part_mixed_phase_20261210.md) applies with q₀ in place of q for each odd character. For J≤j≤L/12 it gives exponential absolute mass in L: its bound for a fixed effective odd character and all dyadic frequencies at level j is q₀^(2b)·2^(−(b−3)(j−1)/2) for b=floor(L/(j+1)); sum over the at most q odd characters and L levels. For j>L/12 use [the short terminal panel](https://github.com/eliottcassidy2000/math/commit/78c3e995437c27cf19052a7d9f4aa6f610aba14d), with three full blocks for absolute mass and two for squared mass. The terminal length is Ω_ε(L) in the respective k-ranges. The extra odd-summary and odd-character factors are exp(O(log q)) and hence negligible. Fourier inversion and Parseval now give the claimed bounds for Y and thus for the corresponding odd classes of H.

In the [short-score interval argument](harmonic_chan_pak_joint_short_interval_residue_law_20261210.md), take any fixed λ<1/2, X^(1−λ)≤Δ≤X, and k≤((1−2λ)/3−ε)log₂ X. The available unpinned middle has L=(1−2λ)log₂ X−O(log log X). Consequently the same presentation asymptotic (2 log 2+o(1))Δ/(2^k q) holds uniformly in every odd class for arbitrary odd q up to exp(c_λ√(log X)), with c_λ sufficiently small. The proof weights the endpoint bins before counting phases, so the uniform relative Fourier estimate is what permits the growing q.

The operator 2−5X+2X² also explains the local obstruction and repair: at the odd order 3 the geometric parts collapse, but the correction for a pair of adjacent marks gives an exact unit response. At other odd orders, keeping a short run of consecutive readings localizes an otherwise long-range interaction without demanding equal outgoing states modulo q. Neither conclusion identifies the distinct represented integers.
