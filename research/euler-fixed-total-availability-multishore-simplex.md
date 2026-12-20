# A shared availability budget across k independent selector sides

The [fixed-total two-side law](https://github.com/eliottcassidy2000/math/blob/2e4e8c4c870a5c58c5ebdcce3b271415bf52aca1/research/gilbreath-moving-mark-fixed-total-availability-crossover.md) generalizes to any fixed number k of **disjoint** selector sides supplied by one common optional-edge budget. This may represent several single-transition read banks with their compulsory stars already supplied. It does not model a multi-transition bank with shared physical optional edges.

Let the side sizes be m_i, M=Σm_i, α_i=m_i/M→a_i>0, and make exactly M+h of the 2M optional edges available uniformly. Write W_m(s)=binom(2m,m+s)−binom(2m,m+s+2) for 0≤s≤m and zero otherwise. The success probability is exactly

    P(h) = (Σ_{s_i≥0, Σs_i=h} ∏ W_{m_i}(s_i)) / binom(2M,M+h).

For 0≤h=o(√M), uniformly along such sequences,

    P(h) ~ [4^k / (π^((k−1)/2) ∏ a_i^(3/2))]
             binom(h+2k−1,2k−1) M^(−(3k−1)/2).

So a small surplus has degree 2k−1 in the number of sides, rather than the direct-product crossover. At exact half, three comparable sides have order M^(−4), versus M^(−3/2) with independent fair availability.

The proof retains the shared sum until the end. The probability of any particular split (s_i) in the small-surplus range is uniformly asymptotic to 1/[ (πM)^((k−1)/2) ∏√a_i ], by applying Stirling to ∏binom(2m_i,m_i+s_i)/binom(2M,M+h). Given the split, the conditional success factors are W_{m_i}(s_i)/binom(2m_i,m_i+s_i) ~ 4(s_i+1)/m_i, uniformly. The remaining sum of ∏(s_i+1) is the coefficient of z^h in (1−z)^(-2k). The finite identity follows by counting the disjoint optional edges on each side.

In the diffusive window h/√(M/2)→λ>0, put X on the hyperplane ΣX_i=λ with Gaussian mean λa and covariance diag(a)−aaᵀ. Then

    M^(k/2) P(h) → (2√2)^k/(∏a_i) · E[∏X_i · 1{all X_i>0}].

Indeed Stirling on the same ratios gives the local Gaussian law of the normalized split in the first k−1 coordinates, with the last coordinate determined by the sum. On the compact positive simplex the conditional factors, multiplied by M^(k/2), converge uniformly to (2√2)^k∏x_i/a_i. Hence the sum is a Riemann approximation to the displayed integral. As λ↓0, that integral has order λ^(2k−1): scale the simplex by λ, accounting for k−1 dimensions of volume and k powers in the product. This is a query-availability model, not a claim on the Gilbreath prime tape.
