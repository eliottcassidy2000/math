# The Ferrers hop clock has an exact heat-equation spectral gap

In the [fixed-gap atomic transport graph](https://github.com/eliottcassidy2000/math/blob/cc83176cefae5482cf4ab76852b0debf29ec99d2/research/tournament-31-fixed-gap-atomic-transport-ferrers-lattice.md), give each legal one-site edge hop rate 1 in continuous time. Keep each gap's matching count k fixed. For a gap of v vertices put m=v−k. An active gap means 0<k<m. Its spectral gap is exactly
```
λ(v,k) = 2−2cos(π/(v−k)).
```
In a multi-gap component take the smallest rate over active gaps. A gap with no legal moves contributes only a singleton, not a zero-rate eigenmode. This local Markov chain is not the batch-jump graph and does not require joint moves on the other two clocks.

## Compress the ruled-out sites rather than change the hop law

Write the matching edges as e₁<...<e_k with spacings at least two. Set y_i=e_i−(i−1). Then y₁<...<y_k are simply k distinct occupied sites of an m-site path, so the atomic move exchanges a particle and a vacancy at adjacent sites at rate one. This is a direct graph isomorphism (simple exclusion on a path) and the uniform law on matchings is stationary by reversibility.

For a configuration let H_j be the number of particles at sites ≤j, for j=0,...,m, with H₀=0 and H_m=k fixed. A hop across bond j changes H_j by exactly one; its drift is
```
ℒ H_j = H_(j+1) − 2H_j + H_(j−1).
```
Use the same oriented-bond Poisson clocks for all configurations. The order H≥H' at every site is preserved. For example, if H_j=H'_j and the upper profile would hop down at j, then its neighbor values are H_j−1 and H_j. The lower profile's unit increments and coordinatewise order force those same neighbor values, so it hops down as well. The check for the lower profile hopping up at a tie is analogous. This sandwiches any trajectories between the left-packed and right-packed initial conditions.

For their nonnegative height difference define Z=Σ_(j=1)^(m−1) sin(πj/m)(H_j^upper−H_j^lower). Summation by parts in the displayed drift gives E[Z(t)]=Z(0)exp(−λt). If the chains have not coalesced then Z≥min_j sin(πj/m)>0. The coupling therefore bounds total variation by a finite constant times exp(−λt), implying no nonzero eigenvalue of −ℒ can be less than λ. Conversely the same sine-weighted sum of H_j minus its stationary mean is a nonconstant eigenfunction with eigenvalue λ. This proves equality without importing a general graph spectral-gap theorem.

On a product of gaps, generator eigenvalues add, so the slowest active factor controls the gap. With total matching count K but a choice of component, write C_j=floor(v_j/2). For a candidate slow gap i the least possible positive matching count is max(1,K−Σ_(j≠i) C_j), provided it is ≤K and gives an active gap. The slowest component is obtained by maximizing m_i at those feasible counts. Thus the slowest clock is not necessarily the longest uncompressed gap; a big mandatory local matching can speed it up by shortening the actual particle path.

This differs from the [batch histogram](./tournament-31-fixed-gap-full-batch-distance-transfer.md): two registers can have the same number of changed edges yet relax on different compressed paths. The [named long-gap ceiling](./tournament-31-long-clock-gap-and-batch-transport-cutoff.md) of 16 vertices implies all active local factors have m≤15, giving the uniform rate 2−2cos(π/15). The explicit gap of length 15 can realize m=14 by taking one matched edge there. Neither claim requires a physical simultaneous realization across the three clocks.

## The full time-correlation shadow of the static histogram

At equilibrium, let η_i indicate occupancy at compressed position i, and p_t be the reflecting one-particle heat kernel. Put c=k(m−k)/(m(m−1)). Sampling uniformly without replacement gives the initial covariance matrix c(I−J/m). The one-site expectation follows the same discrete heat equation (apply the generator at its two incident bonds). Hence
```
Cov(η_i(t),η_j(0)) = c[p_t(i,j)−1/m].
Cov(H_a(t),H_b(0)) = c Σ_(i≤a,j≤b) [p_t(i,j)−1/m].
```
This is exactly the time-dependent counterpart of the prefix counts in the [Gaussian-distance transfer](./tournament-fixed-gap-atomic-schedule-Gaussian-distance.md). The slow eigenmode is already visible in every strict prefix: summing its normalized cosines gives sqrt(2/m) sin(πa/m)/(2 sin(π/(2m))), which is positive for each 1≤a<m. Thus all of those cross-prefix covariances have nonzero leading coefficient at λ, irrespective of occupancy k as long as the gap is active.

The old [heat-kernel algebraicity session](https://github.com/eliottcassidy2000/math/commit/1402defccec269f7f45f9ecc2e0116076ad39573) distinguishes algebraic eigenvalues from the real-time exponential, which are again separate here. The [necklace stabilizer session](https://github.com/eliottcassidy2000/math/commit/b317c6b4c252edea9f5d69deeee3db4cbc5ddf98) distinguishes an abstract orbit from an ordered frame: the prefix witness would be lost if we forgot where the barrier cut lies. And the [fixed-gap batch histogram](./tournament-31-fixed-gap-full-batch-distance-transfer.md) gives a third operation, replacement rather than time, to which this heat correlation does not apply.
