# Sharp total-variation Poisson approximation for the fast count

December 10, 2026. [The fast geometric modes](harmonic_erdos50_fast_modes_mod_poisson_20261210.md) have means m_j with sum L_a=log a+O(log a/a) and sum m_j²→ζ(2). [Euler's mixed-Poisson construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894831343179) identifies their latent centered Gumbel fluctuation. In total variation the Poisson approximation is nevertheless sharp:
    d_TV(C_a, Pois(log a)) ~ ζ(2) φ(1)/log a,
where φ is the standard normal density. A signed correction of order 1/log a gives an O((log a)^(-3/2)) remainder in ℓ¹ when the current exact variance of the latent rate is used.

Let Λ=∑_j m_j E_j with independent unit exponentials, so C_a|Λ is Poisson(Λ). Put L=EΛ=L_a, Y=Λ−L, v_a=E Y²=∑m_j². Since the square sum stays bounded and the maximal m_j does too, E exp(tY) is bounded uniformly in a for all |t|≤t₀>0: use log E exp(tY)=∑[−t m_j−log(1−t m_j)]≪ t²∑m_j². In particular Y's third absolute moment is bounded and its tails are exponentially small.

Write p_n(λ)=exp(−λ)λ^n/n!. Taylor's formula in the rate yields the ℓ¹ expansion
    Pr(C_a=n)=p_n(L)+(v_a/2)p_n''(L)+r_n,
    sum_n |r_n|=O(L^(-3/2)).
For the bound, on |Y|≤L/2 the third rate derivative has ℓ¹ norm ≤√(3!)/λ^(3/2) for every intermediate λ. More generally, the polynomial λ^k p_n^{(k)}(λ)/p_n(λ) is the coefficient k! [s^k] of (1+s)^n exp(−λs). Averaging the product of two such generating functions over n~Pois(λ) gives exp(λ s t), proving squared norm k! λ^k and the stated ℓ¹ bound by Cauchy–Schwarz. The complement |Y|>L/2 contributes exponentially little to the Taylor approximation in ℓ¹, including the removed powers of Y. The linear term vanishes because E Y=0.

Finally
    L ∑_n |p_n''(L)|
       = E |((N−L)/sqrt L)^2 − N/L|,   N~Pois(L).
It converges by the Poisson CLT and uniform integrability to E|G²−1|=4φ(1). The ℓ¹ term above and the factor 1/2 in total variation give d_TV∼v_a φ(1)/L. Changing the reference Poisson rate from L_a to log a costs at most O(|L_a−log a|/sqrt(log a)) by the k=1 derivative bound, negligible at this scale. In particular matching both mean and variance matters: the first visible deviation is exactly the second rate derivative, not the large-deviation pole crossover.
