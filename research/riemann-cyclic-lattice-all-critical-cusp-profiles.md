# All critical short-vector profiles of cyclic index-N lattices

The [primorial crossover](https://github.com/eliottcassidy2000/abstract-structures/blob/d186135c1199d1638afb0e8697579d5701a2756b/abstract-concepts/cyclic-lattice-short-vector-exact-cusp-law.md#critical-primorial-scale-an-exact-limiting-profile) is one endpoint of a complete family. Put y=log(3N), R=y^u for fixed u>0, and choose a uniform cyclic index-N sublattice of Z². Every subsequential normalized cusp profile is
```
P(λ₁≤y^u)/(y^(2u)/N) → (3/π) P(T_a≤u),
T_a = sum of Poisson jumps with intensity a(x) dx/x on (0,1],
0 ≤ a(x) ≤ 1 measurable.
```
Every such retention profile a is attained by some sequence of integers N. Thus the Dickman curve (a=1) is the pointwise smallest possible limit and the generic constant 3/π (a=0) is the largest. The two endpoints are not the only cases: retaining a fixed fraction θ of each logarithmic band gives the generalized Dickman law of intensity θ dx/x. For Poisson background see [Arratia–Barbour–Tavaré](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/poissondirichlet-distribution-and-the-scaleinvariant-poisson-process/D4F5741647F99327F8BE1BE114C057C).

## Necessity: learn the support on logarithmic prime bands

Use the multiplier M from the exact primitive-direction formula in the linked cusp law. Its prime exponents S_p are independent; P(S_p≥1)=1/(p+1), and P(S_p≥s)≪p^(-s) for s≥2 uniformly in the valuation of N. Consequently replacing S_p by its nonzero indicator has L¹ error O(1/log y) in T_N=log M/log y, since ∑_p log p/p² converges. Prime factors p>y also contribute O(1/log y) in mean, using ∑_(p|N)log p≤log N and p>y. The band p≤y^η contributes O(η)+o(1) in mean by the prime Mertens estimate.

On every compact subinterval of (0,1], extract a vaguely convergent subsequence of
```
ν_N = ∑_(p|N, p≤y) (1/p) δ_(log p/log y).
```
The full prime band measure tends to dx/x by partial summation, so the limit is dominated by dx/x and has the claimed density a. On each band away from zero the individual Bernoulli probabilities tend uniformly to zero. Expanding the log Laplace transform and using the three negligible contributions above gives
```
E exp(−sT_N) → exp(∫_0^1 (exp(−sx)−1) a(x) dx/x).
```
This is the Poisson sum T_a. It has no positive atoms: on any compact band the conditional jump distribution given at least one jump has a density. If total intensity is infinite, the no-jump probability above η tends to zero; if finite, the only atom is at zero. The primitive-direction cusp formula now sandwiches as in the primorial case, since the primitive-direction count tends to 3/π when R/M tends to infinity and vanishes when R/M<1. Every u>0 is a continuity point of the limiting CDF. Poisson thinning couples T_a≤T_1 and T_a≥0, giving the extremal curves.

## Sufficiency: fill bands, not valuations

Given a, approximate its integrals over any finite partition of [η,1]. In a band y^r<p≤y^s, choose a subset of primes with harmonic weight tending to ∫_r^s a(x)dx/x; the full band has weight tending to log(s/r), and greedily taking primes until that budget is reached incurs at most y^(−r)+o(1). Choose y successively large for increasingly fine partitions and let η decrease to zero. Take N to be the product of the selected primes, then pad with a power of 2 so log N=3y+O(1). This is possible by the prime number theorem since the product of all primes up to y has logarithm (1+o(1))y. The extra exponent of 2 changes neither the limiting band measure nor the multiplier law on the critical scale. Replacing log y by log log(3N) changes the scaling by 1+o(1), so every a is realized in the original normalization.

The band measure is recoverable from the limiting CDF (equivalently from the Laplace exponent and uniqueness of Laplace transforms of xν, a finite measure). The full local mark therefore lives in a genuine continuum of profiles, not just a choice between primorial and nonprimorial. This is a lattice-shape law without a prescribed congruence on its basis; no cross-prime shtuka comparison is implied.
