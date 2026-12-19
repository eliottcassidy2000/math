# A gcd-sensitive transfer from powerful spans to Erdős #367 and #935

Write Q₂(m) for the powerful part, a_i=(n+i)/Q₂(n+i) for the squarefree exponent-one part at site i, and P=∏_{i=0}^{k−1}(n+i). Fix k≥3.

**Transfer theorem.** Assuming the powerful-span inequality b³h² ≫ x gcd(x,y,z)² stated in [Lower bounds for the span of three powerful numbers, v2](https://hexagonmath.org/2612.02694v2), one has

    ∏ a_i ≫_k n^(k/12),        P/Q₂(P) ≫_k n^(k/12).

Thus the normalized powerful-part ratios in the two block formulations decay as O_k(n^(−k/12)), including every sufficiently large start. The stronger upper target of order n^(2+ε) for the unnormalized powerful part does not follow. This note proves the transfer, not the cited arithmetic input; the source says that the main spacing theorem itself has not been formalized.

For any three distinct sites i<j<l, set R=lcm(a_i,a_j,a_l) and D=R². Each of D(n+i),D(n+j),D(n+l) is powerful. Conversely any multiplier making all three numbers powerful is divisible by D, since each prime occurring simply in one site is absent at another (if a prime divides all three sites, this converse need not hold for those nonconsecutive triples). The forward implication alone is needed. The span b and smaller gap h are fixed multiples of D and their common gcd is at least D. Hence

    D⁵(l−i)³ min(j−i,l−j)² ≫ D³(n+i),

giving R≫_k n^(1/4) and thus a_i a_j a_l≫_k n^(1/4). Multiply over all binom(k,3) triples. Each named site occurs in binom(k−1,2) factors, giving k/12. If p>k−1 it divides at most one site, so its contribution to ∏ a_i agrees with its contribution to P/Q₂(P). The discrepancy at the other primes is at most ∏_{p≤k−1}p^k, giving the second estimate.

The same power follows from a weaker-looking input than the bare span exponent because the artificial common multiplier survives in gcd(x,y,z). Ignoring it would lose half the single-triple exponent. This extends the [minimum dilation for three consecutive terms](https://github.com/eliottcassidy2000/math/blob/adda2cbf71838fc82fc084c7b09c1c3992e50fb7/research/erdos-367-935-938-minimum-powerful-dilation.md) to arbitrary triples for the part of the argument that needs a multiplier.

## Separate direct route from the December 14 manuscript

[The Erdős–Mollin–Walsh conjecture and gaps in powerful progressions, Theorem 1.2(ii)](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L254-L280) claims P₁(N−1)P₁(N)P₁(N+1)>N^χ/1173, with χ=5/3−√(5/2)>0 and P₁ the simple-prime product. The same all-start vanishing conclusion already follows directly from this stated result, without a powerful dilation: apply it to each disjoint consecutive triple and use the small-prime transfer above. This gives exponent χ floor(k/3). No independent verification of that manuscript is claimed here.

## Open handoff

To make this a standalone resolution of the vanishing part, check the gcd-normalized span input (or the explicit simple-prime input) end to end. To make progress on the n^(2+ε) target, a three-site estimate would have to be replaced by a much stronger joint estimate; multiplying overlapping triples does not create that strength.
