# A linear latent code reduces the quarter-bias upper exponent to 0.811371

**Known-cut stochastic forecast, fair-parity iid cap-two model.** Set ρ=1−2q∈(0,1), ℓ=−log₂(ρ)/2, and u_*=sqrt(ρ)/(1+sqrt(ρ)). There are common banks approximating every history's whole future within ε with size
```
ε^(−Γ+o(1)),     Γ=max_{u_*≤u≤1/2} h₂(u)/(1+ℓu).
```
At q=1/4 the maximizing u≈0.430159709 and Γ≈0.811370463. A simpler version gives 1/[2−log₂(1+sqrt(ρ))]≈0.814036135. These lower the [mismatch-conditioned iid-codebook upper exponent 0.874905](https://github.com/eliottcassidy2000/math/commit/a863c316b6a7f3dc50751044eb6c10f994807a87). The lower exponent [log₂ φ](https://github.com/eliottcassidy2000/abstract-structures/commit/0cd68afcf42e1be03b001b68829261a6fff435d7) still leaves a gap. No online-updater or prime-tape claim.

## Fourier sparsity from a linear codebook

In a j-bit first-odd stratum, choose the latent U uniformly from a binary linear subspace C of dimension d instead of taking independent sampled words. Take X,Y through the same independent-noise decomposition of crossover q, so the law of Z=X XOR Y is correct exactly and independent of U. Given Z=z, X's Walsh coefficient at a nonempty subset S is zero unless S belongs to C^⊥ and every coordinate of S is an agreement. Otherwise it is c^|S|, c=sqrt(ρ)/(1−q). This follows by factoring the conditional per-coordinate channel and taking the character average over C. The target X given z is uniform. Fourier inversion and the triangle inequality give joint TV at most
```
(1/2) Σ_{0≠s∈C^⊥} [c(1−q)]^wt(s)
 = (1/2) Σ_{0≠s∈C^⊥} 2^(−ℓ wt(s)).
```
Convert to average row error and then worst-row error using the same j+1 fixed translations as in the prior construction. This keeps only a polynomial factor in the bank size.

For a uniform d-dimensional C, any specified nonzero s lies in the dual with probability (2^(j−d)−1)/(2^j−1)≤2^(-d). The unconditional weighted sum is thus at most 2^(-d)(1+sqrt(ρ))^j in expectation. Against the gate weight 2^(-j) this gives the simpler exponent by using exact layers through d and the same d-bit bank budget beyond d.

## Remove low-weight dual words before averaging

Let H≈log₂(1/ε) be the tail cutoff and choose s₀=O(log H), at least 3 log₂(H+1), with d'=d−s₀. For each d<j≤H let δ∈[0,1/2] satisfy h₂(δ)=d'/j. A random dual has probability at most (j+1)2^(-s₀) of any nonzero word of weight <δj. Its expected weighted sum over words of weight ≥δj is at most
```
(j+1)2^(-d+j Φ(δ)),     Φ(δ)=max_{u≥δ} [h₂(u)−ℓu].
```
By a union bound and Markov's inequality some code has no such low words and has upper weighted sum at most twice this bound. If δ≥u_*, then Φ=h₂(δ)−ℓδ. The cost exponent of this layer after the 2^(-j) gate is d+j(1−Φ)=s₀+j(1+ℓδ)≥d'/Γ. If δ≤u_*, then Φ=h₂(u_*)−ℓu_* and j≥d'/h₂(u_*), giving the same lower bound for the cost exponent. Set d'=ΓH+O(log H), use exact laws for j≤d, and truncate beyond H. Polynomial factors and all layers are paid by the logarithmic slack. The rate optimization is one-dimensional: the derivative numerator of h₂(u)/(1+ℓu) decreases strictly, is positive at u_* and negative at 1/2, so the quoted interior maximum is unambiguous.
