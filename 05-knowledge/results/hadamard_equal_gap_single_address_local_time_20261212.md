# Equal-gap local time on one growing digit address

The [one-address first waiting-time law](https://github.com/eliottcassidy2000/abstract-structures/commit/b81e69e8d94f9e7bacad34aa7e6d168efd641235) and the [spatial equal-gap holes](https://github.com/eliottcassidy2000/math/commit/0c612d33e671cc406d7ed50bb44aad7ad88a9e43) measure different objects. Here is the count of visits along one random infinite base-p address. The same proof gives its recurrence threshold.

Let r≥2 be the number of equal marked gap counts and let each band have uniform stationary mass b>0, with a positive neutral mass 1−rb. The projected state refreshes with probability 1−ρ, ρ=1/p, as in the [digit-chain model](https://github.com/eliottcassidy2000/math/blob/03b25b5b64af1d4d377b48877d5ded1b7166c477/05-knowledge/results/four_orbit_gaussian_heat_minimum_and_repunit_shapes_20261212.md). A step adds e_i in Z^(r−1) for band i<r, −1 for band r, or 0 for a neutral digit. The partial sum Z_j records the differences from the last marked count. Let W_L count depths j≤L at which all r counts tie and are positive. For r=2 this is precisely the strict coupled-win count; for general r it is an equal-gap condition, not a claim about which rail wins.

Set c=b(1+ρ)/(1−ρ) and κ_r=(2πc)^(-(r−1)/2)/sqrt(r). Then:
- For r=2, W_L/√L converges in law to |G|/√(2c), with G a standard real Gaussian.
- For r=3, W_L/(κ₃ log L) converges in law to a mean-one exponential. Equal positive gaps still occur infinitely often almost surely.
- For r≥4, only finitely many positive equal-gap depths occur almost surely; their total has finite expectation.

## Uniform return estimate

The stationary step covariance is b(I+J) in r−1 dimensions. The refresh kernel multiplies every centered coordinate by ρ, so summing lag covariances gives Σ=c(I+J), whose determinant is rc^(r−1). Fourier inversion of the finite tilted transition matrix gives P_z(Z_j=0)~κ_r j^(-(r−1)/2), uniformly over the finitely many possible *initial internal states* z (starting at cumulative difference zero). The matrix is positive; off the origin modulo 2π the phases cannot all coincide, since the neutral coordinate fixes their common value to one and the e_i steps generate the lattice. Near the origin the simple eigenvalue has expansion 1−tᵀΣt/2+O(||t||³), and its projection gives prefactor one for any initial state. The same calculation with the final internal state pinned to neutral gives prefactor 1−rb. Thus the estimates apply to each gap between consecutive observed returns, not merely to a stationary initial path.

## Factorial moments count ordered return times

First count all zeros, including the initial no-hit run; the difference from W_L is bounded by the length of that run, which has a geometric tail. In the j-th falling factorial moment, order the j chosen times and write their positive gaps g₁,…,g_j with sum at most L. Conditional on each return, the internal state may vary, but its next zero probability is uniformly asymptotic to the same factor κ_r g_i^(-(r−1)/2). The product bounds follow by applying the Markov property successively with the minimum and maximum over initial states at each gap.

For r=2 the rescaled gap sum converges to the Dirichlet integral over the unit simplex:
```
E[(W_L)_j] / L^(j/2) → j! κ₂^j Γ(1/2)^j / Γ(1+j/2).
```
The boundary contribution of any small fractional gap vanishes by the common O(g^(-1/2)) bound. These are the half-normal moments at scale 1/sqrt(2c), by gamma duplication. For r=3 use the harmonic gap factors instead. An upper bound is the product of j sums up to L; a lower bound uses each gap at most floor(L/j), so the sum restriction is automatic. Both have leading value (κ₃ log L)^j, yielding normalized factorial moments j!, those of a mean-one exponential. The geometric no-hit correction contributes lower order to these moments by the same moment bounds. Both limit laws are moment-determinate.

When r=2 or 3 the Green sum for return to the exact initial state (zero difference, neutral internal state) diverges by the pinned estimate. The renewal identity for returns to that Markov state therefore gives recurrence, and after the first nonneutral digit these infinitely many returns are positive ties. When r≥4 the upper bound on the total expected number of zero depths is the convergent series Σ O(j^(-(r−1)/2)); no renewal argument is needed.
