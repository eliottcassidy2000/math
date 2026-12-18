# A local Gaussian for exact conditioned one-counts

Strengthen [Hadamard's conditioned bit-count CLT](https://github.com/eliottcassidy2000/math/blob/d1717ae63e7c23757d5adcee1ff6fbecb3a53ca2/research/gilbreath-bayes-deficit-conditioned-bit-count-clt.md). Let K_m count ones on a length-m prefix sampled with probability proportional to its contribution to the remaining Bayes deficit. With the same μ and σ²>0 as in that CLT, uniformly over all integers k,
```
P(K_m=k) = exp(−(k−μm)^2/(2σ²m)) / sqrt(2πσ²m) + O(1/m).
```
There is no parity sublattice. A conditional refinement: given any sequence of counts in the central window |k−μm|≤C√m, the right endpoint distribution converges to the same terminal distribution as without the count constraint.

## Why no nonzero Fourier twist survives

In the weighted space of [the unweighted spectral-gap proof](https://github.com/eliottcassidy2000/math/blob/d64509af7d8924b8b8905dbc096be80c015d3450/research/gilbreath-switching-law-bayes-deficit-exact-exponential-rate.md), let T_θ weight the doubling transition by exp(iθ). Write Λ for the unweighted leading eigenvalue. Pointwise domination gives |T_θ^m f|≤T_0^m |f|, hence spectral radius ≤Λ. The tail norm (after removing finitely many output rows) has the same bound as in the unweighted proof, with essential radius <Λ uniformly in θ: the absolute normalized row weights are unchanged. Thus an eigenvalue on |λ|=Λ would have an eigenvector f there. Positivity gives T_0|f|≥Λ|f|. Apply the strictly positive left Perron vector to force equality, so |f| is proportional to the positive right Perron vector. Equality in each triangle inequality then forces the local complex phases to match. Around every closed loop of length L with K doubling steps this yields
```
exp(iθK) = (λ/Λ)^L.
```
The two loops with (L,K)=(2,1),(5,2) have determinant −1. Writing λ/Λ=exp(iψ), their conditions imply θ=2ψ and 2θ=5ψ mod 2π. Hence ψ=θ=0 mod 2π. Compactness and operator-norm continuity give uniform exponentially small normalized powers on every closed set of θ away from zero: use the spectral radius formula locally and cover by finitely many neighborhoods.

## Fourier inversion

Near zero the isolated Perron expansion is A(θ) exp(m[f(iθ)−f(0)]) plus an exponentially small error, with A(0)=1 and A(θ)=1+O(|θ|). By the earlier CLT proof f(iθ)−f(0)=iμθ−σ²θ²/2+O(|θ|³). In the inverse Fourier integral the error relative to the Gaussian integrand is bounded in absolute integral by
```
O(∫ (|θ|+m|θ|³) exp(−c mθ²) dθ) = O(1/m).
```
Here choose the neighborhood small enough that its quadratic negative real part absorbs the cubic bound, and bound the Gaussian tail and the complementary integral exponentially. The exp(−ikθ) factor is unimodular, so the error is uniform in k.

For a fixed terminal state a, replace the original payoff h by h times its indicator at a. The same proof uses A(0)=π(a)h(a)/π(h), where π is the left Perron vector, and gives the joint local Gaussian with this multiplicative endpoint weight. Dividing by the count law in a central window gives convergence of each endpoint probability. Since the limiting weights sum to one, convergence holds in total variation, uniformly in that window (truncate to a sufficiently large fixed finite set of endpoints first).

The two explicit loops are the exact lattice certificate. The result concerns the synthetic Bayes-deficit law and not the observed prime-gap word.
