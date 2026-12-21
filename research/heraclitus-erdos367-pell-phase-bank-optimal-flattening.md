# Flattening the marked Pell quota clock with a finite phase bank

Continue the [Cantor quota clock](https://github.com/eliottcassidy2000/math/blob/da385f7095791beffaf102e3d00318eef8328f85/research/hardy-erdos367-cantor-quota-log-periodic-gumbel.md) and [two-ridge version](https://github.com/eliottcassidy2000/math/blob/394c41f4f62ebe58f974608705ecb705c75d279b/research/heraclitus-erdos367-two-incommensurate-cantor-quota-ridges.md). The same post-coupling Poisson model applies. We do not estimate the unrestricted product in Erdős #367.

Fix the base b>2, codimension δ=1−log_b2 and exponent ν=δ/κ. The earlier positive periodic prefactor D(r,θ) is a constant multiple of P_b convolved with the probability measure λ_r of atoms at log_b(j)/ν and weights (1−r)r^(j−1), j≥1. Here r=1/s and α(s−1−log s)=1 as in the quota proof. A phase menu μ is a positive probability measure on the phase circle. An M-arm menu convolves D by an M-atom μ, up to a θ-independent positive prefactor. To implement an atom translation τ_i, use local quota depression floor(L a_i dist^ν), a_i=b^(−ντ_i), and give its disjoint arm length proportional to μ_i a_i^κ. Indeed local phase shifts by −τ_i and the leading prefactor is multiplied by a_i^(−κ); the same Riemann-sum and relative Poisson tail estimates as for two arms apply to any **fixed finite** bank as m→∞.

## Exact best-order phase suppression

Let E(μ)=supθ |(D*μ)(θ)−D̄|. All nonzero coefficients of P_b have modulus between c_b/(1+k²) and C_b/(1+k²): take the difference of the two fractions in the two-ridge calculation. As |λ̂_r(k)|≤1, the uniform bank of shifts 0,1/M,…,(M−1)/M removes every harmonic except the multiples of M and hence **E(μ)≤C/M²**. Its mean remains D̄; its phase correction to the Gumbel center has the same order, by log differentiability and positivity.

If **r<1/2**, the quadratic decay in M is best possible for every positive M-arm bank, regardless of its phases and masses. The j=1 atom has weight 1−r, so |λ̂_r(k)|≥1−2r at every k. Apply the Fejér kernel of order 2M to μ×μ. All off-diagonal terms are nonnegative and the diagonal contributes (2M+1)Σ μ_i²≥(2M+1)/M. Equivalently, the Fourier sum
```
Σ_(|k|≤2M) (1−|k|/(2M+1)) |μ̂(k)|² ≥ (2M+1)/M .
```
After removing k=0, the unweighted square sum over 0<|k|≤2M is at least one. Each transfer coefficient there has absolute value at least c(1−2r)/M². Parseval bounds the L² deviation below by the same order, and the sup norm is at least the L² norm. Thus inf E(μ)=Θ(M^−2). For r<1/2 the uniform bank also retains a genuinely nonzero first surviving harmonic at M. The restriction corresponds to α<1/(1−log 2); the upper bound does not need it.

Even for any fixed 0<r<1, **no finite positive phase bank makes the phase exactly flat**. If it did, the never-vanishing Fourier coefficients of P_b would force all nonzero Fourier coefficients of λ_r*μ to vanish. This would make that measure the uniform measure, but it is a nonzero pure point probability measure. The resulting residual is thus structural rather than a phase sampling artifact. No estimate here interchanges the large-label limit with M→∞; the M-rate describes the exact limiting prefactor for each finite menu.
