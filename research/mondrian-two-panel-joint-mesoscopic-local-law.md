# A joint local law for the Mondrian optimum and either inner arm

Combine the [Gaussian minimum](https://github.com/eliottcassidy2000/math/blob/c1a68bd6f6ff4d47d31eac8b984ec4f4157bab65/research/mondrian-two-panel-typical-dyadic-gaussian-law.md) and [all-minimizer arm rigidity](https://github.com/eliottcassidy2000/math/blob/5295933b6ebbff2a4c84d679577e8805e3fb324c/research/mondrian-two-panel-minimizer-arm-rigidity.md). Uniformly choose N in [2^k,2^(k+1)). Write d_N for the optimum and a_N for either arm of any minimizing square in the two-24-panel slicing grammar. Set

    D_N = d_N − N/5 + k/5,
    J_N = a_N − 2N/5 − k/10.

For any width w=w_k with log k ≪ w ≪ sqrt(k), where the ratios tend to infinity and zero respectively, and uniformly for (x,y) in compact sets,

    Prob[(D_N,J_N) ∈ (x,y)sqrt(k) + [0,w)^2]
      = (w²/k) φ_Γ(x,y) (1+o(1)),

where φ_Γ is the centered Gaussian density with covariance
```
Γ = [ 3/125  −3/250
     −3/250   53/500 ].
```
The assertion is unchanged whether one fixes a rule selecting the minimizer and the arm, asks for *some* minimizing arm to satisfy the window, or asks that *every* minimizing arm satisfy it. This is a local law on windows above the logarithmic geometric error, not on windows of bounded width.

## First prove the individual lattice-atom theorem for the two counters

In the remainder-five binary divider, record both bit rewards (e,b). Write P(θ,ψ) for its five-by-five transition matrix with each edge weighted by exp(i(θe+ψb)). The untwisted chain is irreducible and aperiodic, and the origin has a simple eigenvalue 1. **No other point on the frequency torus has a unit-modulus eigenvalue.** To see this, the sup-norm equality for such an eigenvector propagates along all edges, so every directed cycle must have its edge-phase product equal to the corresponding power of the eigenvalue. The loop at remainder 0 has reward (0,0), forcing eigenvalue 1. The loop at remainder 4 has reward (1,1), forcing θ+ψ=0 modulo 2π. The cycle 0→1→2→0 has reward (2,1), forcing 2θ+ψ=0 modulo 2π. This forces θ=ψ=0. Thus no parity or nontrivial coset of the lattice is invisible to the counter.

The tilted-matrix expansion at zero from the joint Gaussian theorem gives leading log eigenvalue

    i(θ+ψ)/2 − (θ,ψ) Σ (θ,ψ)^T / 2 + O((|θ|+|ψ|)^3),
    Σ = [1/4  1/20; 1/20  1/4].

Its prefactor for any fixed start and unconditional end is 1+O(|θ|+|ψ|). Fourier inversion proves, uniformly over integer z∈Z²,

    Prob[(sum e,sum b)=z]
      = k^(-1) φ_Σ((z−(k/2,k/2))/sqrt(k)) + O(k^(-3/2)).

For the error, away from zero compactness and the strict spectral radius bound give exponential decay. In a small fixed neighborhood the eigenvalue has Gaussian damping. On the ball of radius k^(-2/5), the cubic remainder and prefactor contribute at most O(k^(-3/2)) after integration in two dimensions; between that ball and the fixed neighborhood there is stretched exponential decay. The fixed leading input bit places the start remainder at 1. The count s₂(floor(N/2)) differs from sum e by at most one, so keep the genuine lattice theorem on (sum e,sum b) and use this bounded correction only at the geometric step.

## Pass through the optimizing geometry

On the prior good-address event and with v₂(N)=O(log k), the actual pair (D_N,J_N) differs by O(log k) in both coordinates from

    M [(sum e,sum b)−(k/2,k/2)],     M = [−1 −1; −2 3]/5.

This is uniform over all minimizers and both arms; the excluded probability is O(k^−3). The lattice M Z² has covolume 1/5. An unscaled rectangle of side w contains 5w²+O(w+1) transformed lattice points, uniformly over translations, by comparison to bounded fundamental cells along its boundary. On a rectangle of width w≪sqrt(k) around a bounded standardized center, the Gaussian density varies by o(1). Summing the atom theorem therefore gives precisely w² φ_Γ/k, since Γ=MΣM^T and its density incorporates the factor 5. Enlarging or shrinking the window by O(log k) changes the count of possible boundary atoms by only O(w log k+(log k)^2), and the rare bad counts have negligible mass compared with w²/k. This also proves the simultaneous all-arm formulation.

The archive transfers are the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) root-mark versus cycle tests (B01), the sharp precision boundary (A03), and the common left offset versus local cone (C13). Here two closed tours kill the spurious Fourier resonances; the separate geometric cutoff determines the smallest window to which this argument transfers. A perfect local limit for the raw counters does not by itself imply a unit-scale local limit for the minimum.