# A second-order fixed-quota correction by finite differences

This strengthens the simultaneous first-order signed-curvature results of [Neményi](https://github.com/eliottcassidy2000/math/blob/a47e96f1de8bbe90d2878688ec43729eeb2d1c6a/research/nemenyi-selector-signed-fixed-quota-curvature.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/e0c67667385e53e95c7296049294fc9f42f40d5e/research/gauss-selector-critical-window-signed-finite-population-correction.md). It uses only a scalar factorial-moment identity, so no label independence or pair-only condition is needed.

Let r of N physical sites be omitted uniformly without replacement; K are in the core. As before a_j∈[0,1] is the allowed fraction of distinct j-sets, F(x)=exp(−x)Σ a_j x^j/j!, and μ=rK/N. Use

    A=1/r+1/K−1/N,    B=1/r²+1/K²−1/N²,    D_s=μ^s F^(s)(μ).

For r and K comparable to √N with fixed comparison constants, uniformly over the entire allowed-subset table,

    P = F − (A/2)D₂ + ((A²−B)/4)D₂
                    + (A²/2−B/6)D₃ + (A²/8)D₄ + O(N^−3/2).

In particular one can read the leading finite size effect even at a zero of the first curvature coefficient.

## Proof

Put b_m=Δ^m a_0 and use the immediate bound |b_m|≤2^m. The Newton expansion a_j=Σ_(m≤j) b_m binom(j,m) gives the exact series

    P = Σ b_m μ^m ρ_m/m!,
    F(μ) = Σ b_m μ^m/m!,
    ρ_m = (r)_m(K)_m N^m / ((N)_m r^m K^m).

For m above min(r,K), define ρ_m=0. The first equality is the exact factorial moment of the hypergeometric variable J; the second is the Poisson identity and absolute convergence. On the remaining range 0≤ρ_m≤1 by comparing each factor (1−i/r)/(1−i/N) with 1.

For m≤N^(1/12), expand the logarithm of the product for ρ_m. With S₁=Σ_(i<m)i and S₂=Σ_(i<m)i², the logarithm is −AS₁−BS₂/2+O((1+m⁴)N^−3/2). Exponentiation gives 1−AS₁−BS₂/2+A²S₁²/2 with remainder O((1+m⁶)N^−3/2). The tail over larger m is negligible at any fixed inverse polynomial order, even after a fixed-degree polynomial multiplier, by the bound |b_m|≤2^m and bounded μ.

Now S₁=(m)_2/2, S₂=(m)_3/3+(m)_2/2, and S₁²=((m)_4+4(m)_3+2(m)_2)/4. Weighting the series by (m)_s gives D_s. Substitution proves the displayed formula. The same argument at any fixed expansion order works by expanding the product log one power further; sums of powers in m are converted to falling factorials before summing.

## Example

If every two-site omission in the core fails, F(x)=exp(−x)(1+x). At r=K=√N, μ=1 and F''(1)=0. The exact success probability is

    P = 2/e + 2/(3eN) + O(N^−3/2).

This explains why the numerical first-order residual multiplied by N tends to 0.24525296 rather than zero in the original selector check. These are finite sampling results, not assertions about the prime tape.
