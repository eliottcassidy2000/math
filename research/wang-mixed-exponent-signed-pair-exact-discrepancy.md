# One exact discrepancy constant for two different real powers

An application of [Wang, Theorem 1.1 and the full-prefix dyadic decomposition in §7](https://arxiv.org/pdf/2612.20263), following [Shannon's moving dyadic endpoint profile](https://github.com/eliottcassidy2000/math/blob/345978bde5e1e292ee0bcda0eda50e685a7afc48/research/wang-real-power-k2-k3-endpoint-discrepancy-profile.md). The new case mixes **different exponents** and uses full prefixes, so after centering there is only one endpoint per summand and no oscillating discrepancy constant.

Fix α,β>0, 0<θ,φ<43/117, and σ∈{+1,−1}. Let μ_N be the empirical law on the circle of αm^θ+σβn^φ for independently uniform m,n∈{1,…,N}. Put s=θ+φ, c_N=αN^θ+σβN^φ. Uniformly in all arcs I,

    N^s [μ_N(I)−|I|] =
       −σ/(2 αβθφ) ∫_I B₂({x−c_N}) dx + o(1),

where B₂(t)=t²−t+1/6. Therefore the worst-arc discrepancy satisfies

    lim_(N→∞) N^s D(N) = 1/(36√3 αβθφ).

The same result holds if m≠n is required: the total variation cost of removing the diagonal is at most 1/N, and s<1. There is no corresponding deduction for tied or consecutive indices.

**Fixed frequency.** Write e(x)=exp(2πix), A(h)=N⁻¹ Σ_{n≤N} e(hαn^θ). Comparing with the integral costs O_h(1+N^θ) before normalization, by total variation. Substitute y=x^θ and integrate by parts; the upper endpoint gives N^(1−θ)e(hαN^θ)/(2πihαθ), the lower endpoint at zero is zero, and a second integration by parts bounds the remainder by O_h(1+N^(1−2θ)). Since 2θ<1, these errors are o(N^(1−θ)). Multiply the two endpoint formulas, using hσ for the second sum. In positive-exponential Fourier convention this gives
    N^s ∫e(hx)dμ_N(x) = σ e(h c_N)/((2πih)²αβθφ)+o_h(1).
The positive-exponential coefficient of B₂ is −2/(2πih)² for h≠0, which explains both the sign and the translation.

**Uniform tail.** Wang's full-prefix second moment gives for dyadic H
    [H⁻¹ Σ_{h∼H}|A(h)|²]^(1/2) ≪ N^(-1/2)+N^(-θ)/H,
and similarly for φ. By Cauchy–Schwarz and h≈H, the normalized weighted tail on this block satisfies
    Σ_{h∼H} N^s|A(h)A_φ(σh)|/h
       ≪ N^(s−1)+(N^(θ−1/2)+N^(φ−1/2))/H+H^(-2).
Choose a polynomial cutoff G=N^(s+δ) with any δ>0. Summing from J to G costs O(N^(s−1)log N+(N^(θ−1/2)+N^(φ−1/2))/J+J^(-2)). The proposed density has an equally summable normalized tail. For large N it is a probability density bounded by 2. Apply the usual Selberg interval majorant/minorant of degree G to compare μ_N to that density: their integrated error against the density is O(1/G), and each nonconstant coefficient of the two polynomials is O(1/|h|+1/G). Thus the normalized interval error is bounded by O(N^s/G) plus the weighted Fourier discrepancy. First fix J and let N→∞, then let J→∞. This proves uniform convergence even on intervals depending on N. Finally B₃(t)=t(t−1/2)(t−1) has derivative 3B₂ and range 1/(6√3). Its range divided by 3 gives the maximum arc integral of B₂. Moving the arc endpoints through a translation does not change that range.
