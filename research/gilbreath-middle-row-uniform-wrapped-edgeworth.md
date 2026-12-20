# A uniform wrapped Edgeworth law for the all-middle Pascal row

Use the [exact odd-base spin bridge](https://github.com/eliottcassidy2000/math/blob/08f9c0a8c01b3bf7e18525d1d63a66c0f7f89008/research/euler-gilbreath-middle-row-exact-borrow-bridge.md) and [boundary skewness formula](https://github.com/eliottcassidy2000/math/blob/5d04b0481c4012602c20b32ac47bae0176562085/research/euler-gilbreath-middle-row-boundary-skewness.md). In the all-middle base-q row of k digits let C be the carry count of a uniform entry, and let μ,σ² be its exact mean and variance. Write φ for standard normal density and H_j for the probabilists' Hermite polynomials. For every integer n put x_n=(n−μ)/σ and define the signed approximation

    E(n) = σ⁻¹ φ(x_n) [1 + κ₄ H₄(x_n)/(24σ⁴) + κ₃ H₃(x_n)/(6σ³)].

Here κ₃,κ₄ are the exact cumulants. For fixed odd q,

    ∑_(n in Z) |P(C=n) − E(n)| = O_q(k⁻² sqrt(log k)).

The same bound holds after wrapping modulo **any** integer modulus r, uniformly in r, by pushing each term of E to its residue. This extends the [wrapped-normal profile](https://github.com/eliottcassidy2000/math/blob/caa7592382e0c9dc29b49590c12fdc2e2bede11b/research/gauss-gilbreath-carry-residue-heat-profile-strong-end.md) from limiting shape to an absolute finite-row error. It does not give a relative error when the true deviation from uniform is exponentially small.

## A sharp reflected read in base 3

For g=(q+1)/(q−1), the asymptotic center μ_*=(k−g)/2 differs from μ by O_q(q⁻ᵏ). In base 3, 2μ_*=k−2 is integral for every k, so n↦k−2−n is an exact reflection on every residue ring. It kills the entire order k⁻¹ symmetric term, keeping the boundary skew term. If r/σ→s∈(0,∞), put

    W_j(x;s) = ∑_(v in Z) φ(x+sv) H_j(x+sv).

Let P_r denote the wrapped carry law, R_r its reflection, and G_r the wrapping of the point-sampled Gaussian σ⁻¹φ((n−μ_*)/σ), normalized to have total mass one. Then in base 3

    TV(P_r,G_r) ∼ [11/(96k)] ∫₀^s |W₄(x;s)| dx,
    TV(P_r,R_r) ∼ [sqrt(2)/(4 k^(3/2))] ∫₀^s |W₃(x;s)| dx.

The second curve is strictly positive for every s>0: the nonzero Fourier modes of W_j have magnitudes s⁻¹ |2πl/s|^j exp(−2π²l²/s²), l≠0. It is the first boundary asymmetry, one half-order below the dominant even correction. Use the point-sampled Gaussian here: integrating its density over lattice cells would change the order k⁻¹ coefficient.

## Proof of the uniform approximation

Use the bridge matrix with complex tilt t on the incoming borrow bit, M(t)=diag(1,e^t)T, with fixed positive symmetric transition matrix T. The mgf is (M(t)^k)_00/(T^k)_00. On any closed subarc ε≤|θ|≤π of the Fourier interval, every entry of M(iθ)^2 sums two positive-weight paths whose exponents differ by one. Its modulus is strictly less than the corresponding entry of T², uniformly on the closed arc. Grouping steps in pairs bounds the characteristic function by O(η^k), η<1. The argument keeps both parity sheets; no separate peak at π is missed.

On a fixed complex disk around t=0 the bridge formula writes the log mgf as k times an even analytic function plus kt/2, plus an analytic boundary term plus O_q(η^k). Here the evenness is that of Euler's largest eigenvalue after replacing the spin tilt by −t/2. After subtracting iμθ, Taylor to degree five gives

    log E exp(iθ(C−μ)) = −σ²θ²/2 + κ₃(iθ)^3/6 + κ₄(iθ)^4/24
                        + O_q(|θ|^5 + k |θ|^6).

Indeed the fifth coefficient is O_q(1), the sixth-order remainder O_q(k), and the analytic exponentially small term is harmless in the exact coefficients. For sufficiently small real θ the modulus is bounded by exp(−c_q kθ²), from σ²∼gk/4 and the Taylor bound. Put u=σθ. On |u|≤k^(1/16), expand the last exponential once; its discarded part in Fourier L¹ is O_q(k⁻²) since it is bounded by a Gaussian times k⁻² times a fixed polynomial in |u|. The range above k^(1/16) contributes exponentially in k^(1/8) using the Gaussian and the two-step estimate. Inversion of the first terms gives E(n), with uniform pointwise error O_q(k⁻⁵/²).

Sum the pointwise bound over |n−μ|≤Bσ sqrt(log k) for a fixed sufficiently large B. The mgf estimate at real t=±B sqrt(log k)/σ and Markov's inequality make the true tail O_q(k⁻³) for large B; sampled Gaussian times the fixed Hermite polynomials has the same tail bound. This proves the ℓ¹ error. The bounded marks, exact endpoint clock and after-the-fact quotient are important: unlike the [odd-base fixed-modulus resonance](https://github.com/eliottcassidy2000/math/blob/7595dbcab85a70cc2f41941c991b0b52f3641b0c/research/hadamard-odd-base-carry-residue-mixing-mod-six-resonance.md) this is a carry bridge at a named row, and no assertion about its exponentially small Fourier harmonics follows from this absolute estimate.

For the reflected read, replacing μ by μ_* costs exponentially small ℓ¹ by smoothness. The H₄ term is even and H₃ odd, so reflection subtraction exactly doubles the latter. The Gaussian normalization differs from one exponentially by Gaussian Poisson summation. At q=3 the cumulant laws give κ₄/(24σ⁴)∼−11/(48k) and κ₃/(6σ³)∼sqrt(2)/(4k^(3/2)). The residue sums for the absolute value become Riemann sums with spacing 1/σ on a circle of length r/σ; the periodized Gaussian derivatives converge uniformly for periods in a compact subset of (0,∞). This proves both profiles. It uses the [atlas's marked clock principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) to distinguish a quotient that retains the endpoint sign from an ordinary spread measurement. These are statements about Pascal coefficients and not prime gaps.
