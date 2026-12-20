# Dyadic terminal parity mixing has a sharp square-root read factor

Follow [Euler's disjoint Pascal pool factorization](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md#dyadic-pooling-makes-biased-input-almost-fair-at-the-terminal-fringe). If the input bits are independent with absolute sign means at most ρ, put β=ρ^L for the common pool size L. A rank-k terminal parity bank has distance from fair bounded by
`TV ≤ (1/2)sqrt((1+β²)^k−1)`.
In the weak-bias regime kβ²=o(1), this is O(√k β), improving the union bound O(kβ). For the full dyadic bank k=B the order is sharp.

Choose k pivot pools in its binary readout matrix. Condition on all nonpivots, which only translate the output. The map from pivot bits to output is bijective, so compare their independent product with fair bits. The likelihood ratio with respect to uniform signs is ∏(1+b_i X_i), where |b_i|≤β. Its variance is ∏(1+b_i²)−1 by independence and mean zero of the fair signs. Cauchy–Schwarz bounds the half-L¹ distance by half the square root of this variance. Translating and averaging over nonpivots keeps that bound.

When k=B and all pool biases equal β, the full matrix is invertible. For independent fair X_i, orthogonality of different subset products gives
`TV = (|β|/2) E|Σ_i X_i| + O(sqrt((1+β²)^k−1−kβ²))`.
The error is O(kβ²) in the weak-bias regime. The fair walk satisfies E|ΣX_i|=k·2^(1−k)·binom(k−1,floor((k−1)/2)), hence is asymptotic to √(2k/π). This gives the sharp first term β√(k/(2π)) whenever k grows and β√k→0.

**Without independence** the deterministic Fourier test still holds. If R is the row space of the marked parity bank on the original input word X, then
`TV ≤ (1/2)sqrt(Σ_{u∈R, u≠0} |E[∏_{i:u_i=1} X_i]|²)`.
This is Parseval on the observed vector, since each nonzero output character selects exactly one nonzero input row-space word. Thus the relevant statistics on actual primes would be the named subset-product correlations, not the individual pool biases alone. No small correlation for consecutive-prime data is assumed or proved here. The improvement applies to the parity approximation in the audit, not the exact integer-fringe source information.
