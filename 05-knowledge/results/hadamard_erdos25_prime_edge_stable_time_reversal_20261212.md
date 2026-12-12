# The compensated live-prime edge has an exact stable time reversal

This is a statement about the limiting random-bank point process obtained in the [dynamic microscopic prime law](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c). Start the rate 1/b homogeneous Poisson process and let points contract as x -> e^-u x, with independent rate-one exponential lifetimes. Write Pi_u for the stationary process. Define
\[
 Z_u=\lim_{B\to\infty}\left[\sum_{x\in\Pi_u,\ x\le B}\frac1x
                              -\frac{\log B}{b}\right].
\]
The near-zero sum is finite almost surely (not integrably), and the compensated tail above 1 converges in L^2 and almost surely by martingale convergence. Thus Z_u is a totally positively skewed 1-stable variable with Levy intensity dz/(b z^2) for z>0 and with the cutoff convention shown.

## Exact backward transition

Let u>0 and theta=e^-u, and let Z' denote an independent copy of the stationary marginal. Then the backward transition from time u to 0 is
\[
 Z_0=\theta Z_u+(1-\theta)Z'
 +\frac{\theta\log\theta+(1-\theta)\log(1-\theta)}{b}
\]
as a joint-law statement, with the innovation independent of the entire future point process from time u onward. The logarithmic shift, rather than a zero shift, is forced by the 1-stable cutoff.

Proof: at initial unscaled positions, split the points by whether they survive to u. The two independent Poisson processes have intensities theta/b and (1-theta)/b. Exponential memorylessness ensures the survivor branch alone, with fresh independent residual lifetimes, generates the whole future from u onward. For a rate c/b Poisson process let F_c be its compensated reciprocal sum with subtraction (c/b)log B. Scaling a rate 1/b process shows
\[
F_c\ \stackrel{d}{=}\ cZ'+(c/b)\log c.
\]
The survivor process before contraction contributes theta Z_u+(theta/b)log theta to the initial compensation. The dead process contributes F_(1-theta) independently, yielding the formula. This gives a stationary time-reversed Markov process on the compensated weights, not just a two-variable coincidence.

## Shared-jump geometry

For observation times 0=u_0<...<u_m, put u_(m+1)=infinity. Partition initial points by their last surviving observation j. Their intensities are independently (e^-u_j-e^-u_(j+1))/b. Each such point contributes its reciprocal initial position times the vector
\[
 (1,e^{u_1},\ldots,e^{u_j},0,\ldots,0).
\]
The multitime Levy measure is therefore supported on exactly these m+1 rays with the stated weights, with radial measure dz/z^2. This is the correct replacement for covariance, which does not exist at 1-stable scale. Independent observations would keep only coordinate rays and lose the shared jumps.

The same law is obtained by first studying the prime-edge process with fixed reciprocal-weight truncations, using the microscopic joint convergence, then removing the truncations in the Poisson model. To assert this joint law for the *full* centered integer prime mass, one needs a one-time uniform bulk-tail approximation at each of the finitely many observation times; a union bound then suffices, with no new cross-time bulk estimate. This note does not replace that separate analytic estimate.
