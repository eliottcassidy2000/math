# Phasewise averaging has a uniform variance penalty in periodic broadcast

In the [periodic transfer optimization](./hadamard-periodic-broadcast-phasewise-constant-control.md), equivalently [Gauss's physical phase version](https://github.com/eliottcassidy2000/math/commit/98ffd1636782871f1b3e825adfacc1b15d1a3ee7), averaging log fields within each phase optimizes the exponential rate. The objective has **uniform strict curvature per coordinate** on any fixed compact field box, independent of the number of repeated periods. Thus nearly optimal long controls cannot disguise a positive density of within-phase oscillations. The conclusion allows mixed determinant signs.

Let T(e) be the product of Np positive determinant-normalized transfers, and define Ψ(e)=log tr T(e). By expanding the trace on closed two-state paths, it is a log partition function
```
Ψ(e)=log Σ_σ W(σ) exp(Σ_i e_i σ_i/2),     σ_i∈{−1,+1},
```
where W is the product of un-tilted nearest-neighbor matrix entries on the cycle. For fixed phase matrices and a compact range of fields, every spin conditioned on its two neighbors has either value with probability at least δ>0, uniformly in length. This follows directly by comparing the two products of incident positive entries and the bounded field factors.

For any real vector v, the second directional derivative is Var(Σ_i v_i σ_i/2). Color the cycle with at most three independent color classes. Take a color class C carrying at least one third of Σ_i v_i². Condition on its complement; spins in C are then independent and each has conditional variance at least 4δ(1−δ). The variance decomposition gives
```
vᵀ Hess Ψ(e) v ≥ δ(1−δ) Σ_i v_i² / 3 .
```
The one-site loop case is a direct Bernoulli variance bound; the two-site double edge has the same conditional argument with its two incident terms counted separately.

Cyclic shifts by p preserve Ψ. Average those shifts to produce the repeated phase means ē. Strong convexity and the vanishing average linear term at ē give
```
log tr T(e) − log tr T(ē)
 ≥ [δ(1−δ)/6] Σ_i (e_i − ē_i)².
```
Normalizing by Np converts this to a nonvanishing per-edge penalty for fluctuations with positive mean squared amplitude. With determinant ±1 fixed, log trace and log Perron root differ by at most a bounded constant for these products. Indeed the compact family of projective maps contracts uniformly, so the eigenvalue of any periodic return is bounded uniformly away from 1 (and grows with its length), while tr T=Λ±Λ^(-1). The worst-history mean log influence is −2 log Λ/(Np), so the inequality also yields a stability penalty on that objective up to O(1/(Np)). It further shows the p-dimensional minimization itself has a unique phase vector on a product of intervals, unless an interval coordinate is already fixed (uniqueness on the remaining coordinates follows the same way).

No independence of adjacent spins is used. Conditional independence is used only on the color class after the complementary states are fixed. This concerns logarithmic contraction rates of feasible histories, not the probability of observing them.
