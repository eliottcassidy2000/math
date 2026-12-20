# The critical carry-residue modulus has a wrapped-Gaussian profile

The [fixed-row local limit theorem](https://github.com/eliottcassidy2000/math/blob/bd44e6fb3a368dfe154af8e58809a98e82a4630e/research/heraclitus-pascal-fixed-row-exact-covariance-digit-gaussian.md#local-limit-and-residue-mixing-on-deterministic-rows) determines the entire transition, not just the uniform and unmixed regimes. Let X_k be the carry count on a sequence of deterministic rows meeting its condition, σ_k its standard deviation, and M_k the modulus. If M_k/σ_k→c∈(0,∞), the TV limit from uniform is

    F(c) = (1/2) ∫_0^1 | c Σ_(j∈Z) φ(c(x+j)) − 1 | dx,

with φ the standard normal density. It is strictly increasing from 0 to 1 and independent of the row-dependent fractional phase of the mean.

Proof. The uniform local limit, together with Chebyshev and Gaussian tails outside any fixed standardized window, makes the entire integer law TV-close to the discretized Gaussian with its actual mean and variance. On the fixed window, sum the o(1/σ_k) errors over O(σ_k) integers; then send the window to infinity. Passing to residues cannot increase TV. For the discretized Gaussian the residue masses are M_k^−1 times the displayed smooth wrapped density sampled on a translated uniform grid, with o(1) error in aggregate if bin masses rather than midpoint weights are used. Because M_k→∞ and M_k/σ_k is in a compact positive interval, the Riemann sums converge uniformly over translated grids. That removes the phase.

The wrapped density is the circle heat kernel at time 1/(2c²), for the Laplacian with eigenvalues −4π²j². At a later time it is a convolution with a strictly positive probability kernel. The difference from uniform has both signs and is not identically zero; strict triangle inequality under that convolution gives strictly smaller L¹ norm. The same Fourier expansion gives, as c→0,

    F(c) ~ (2/π) exp(−2π²/c²).

For large c use x in [−c/2,c/2] and compare the original φ with the flat density 1/c. Wrapping contributes L¹ error at most 2 Pr(G>c/2), G standard normal. If b=sqrt(2log(c/sqrt(2π))), the exact overlap with the unwrapped density in that interval is 2b/c + 2[Pr(G>b)−Pr(G>c/2)]. Thus

    1−F(c) = 2b/c + 2 Pr(G>b) + O(Pr(G>c/2))
           ~ 2 sqrt(2 log c)/c.

The same profile follows for any lattice local limit of this form; here the carry theorem supplies it without averaging over rows. This describes formal slot carries, not actual prime marks.
