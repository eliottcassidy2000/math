# The sharp clipped divisor budget has a log-2 phase

This refines the [finite-prime first-moment envelope](https://github.com/eliottcassidy2000/math/blob/171a46f163b372e2b8ec2014ccea08ac9695ec57/research/linear_scale_polynomial_divisor_sparsity_and_sharp_clipped_budget_20261214.md). After normalizing by its known power and square-root factor, the envelope need not converge to a single constant: it has a nonconstant periodic leading factor. The result is in **mark depth z**, in the CRT model, not a rate or an oscillation assertion for actual polynomial values up to X.

Let h_p be the number of roots of a fixed primitive irreducible polynomial modulo each retained good prime. Omit any fixed initial segment of primes if needed. Under the original law the independent valuations V_p have Pr(V_p≥j)=h_p/p^j for j≥1. Put
```
u=log 2,    τ=−log(log 2)/log 2,    c=2^τ=1/u,
δ=1+τ−c,    L=∑_(p≤z) h_p/p,
E_p=1+h_p/(p−1),    θ_z=log A−∑_(p≤z) log E_p.
```
Here A>0 is fixed. The clipped first-moment budget is U_z=E min(1,exp W_z) with W_z=θ_z+∑_(p≤z)log(1+V_p). Use the independent tilted law Q under which the p-coordinate is reweighted by (1+V_p)^τ. Define under that law
```
J = ∑_(p : V_p≥2) log(1+V_p),
K(w) = exp(−τw) for w≥0, exp((1−τ)w) for w<0,
P(θ) = E_Q ∑_(j∈Z) K(θ+J+uj).
```
The random sum J is finite almost surely, since probabilities of valuations ≥2 are O_F(p^(−2)) even after tilting. Then the precise asymptotic is
```
U_z = [A^τ B_F e^(−δ L) / sqrt(2π c L)] · (P(θ_z)+o(1)),
B_F = ∏_p [ E( ((1+V_p)/E_p)^τ ) · exp(δ h_p/p) ].
```
The Euler product converges to a positive constant. P is a continuous positive u-periodic function. With all sufficiently small primes omitted it is **nonconstant**.

## Derivation of the phase

The local tilt expansion gives E exp(τW_z)=A^τ B_F exp(−δL)(1+o(1)), with absolutely convergent quadratic-order corrections. Undoing the tilt gives U_z=(E exp(τW_z)) E_Q K(W_z). Couple all z under one infinite product Q. Condition on the entire rare-coordinate environment: the set B of primes with V_p≥2 and their values. At every other coordinate V_p is now Bernoulli with success probability q_p=c h_p/p+O_F(p^(−2)), independent of the environment. Thus
```
W_z = θ_z + J_z + u S_z,
```
where J_z converges almost surely to J and S_z is the remaining Bernoulli sum. For every fixed environment the mean and variance of S_z are cL+O_B(1). Also θ_z=−L+O_A(1) because ∑(log E_p−h_p/p) converges absolutely. Hence for every bounded set of possible values of W_z, the responsible lattice indices of S_z differ from its mean by at most an environment-dependent constant. Here u c=1 is essential.

The central Bernoulli local limit from the cited first-moment proof therefore says that each such index has conditional mass (1+o(1))/sqrt(2π c L), uniformly over these finitely many near-center indices and over their z-dependent phase. It follows by centering in Fourier inversion: the cubic remainder is O(L|v|³) and the modulus bound is exp(−c′ L v²). The conditional maximal atom is O(1/sqrt(L)) whenever at most half the unconditioned Bernoulli variance is removed. Since the expected removed variance is bounded by ∑ O_F(p^(−3)), the complementary environments have probability O(1/L), negligible after multiplying by sqrt(L). On the good environments the contribution from |W_z|>R is uniformly O(e^(−c′R)) after normalization, because K decays in both directions and the lattice spacing is fixed. Dominated convergence, first with bounded |W_z| and then with R→∞, gets the formula; equivalently use the continuous periodization of K and compare J_z with J directly. This keeps the phase θ_z, rather than applying a continuous approximation to an unresolved lattice.

## The oscillation is genuine

For ω=2π/u the first Fourier coefficient of the periodized K is
```
(1/u) [ 1/(τ+iω) + 1/(1−τ−iω) ] ≠ 0.
```
Averaging over J multiplies this coefficient by E_Q exp(iωJ). This expectation is the product of the independent rare-jump characteristic factors. Their distances from 1 are summable, and after omitting a fixed segment their probabilities of a nonzero jump are all <1/2, so none vanishes and the product is nonzero. Thus averaging smooths the oscillation but does not erase it. Finally θ_z decreases without bound with individual nonzero steps tending to zero: ∑ log E_p diverges and log E_p=O_F(1/p). Consequently its phases visit every open arc infinitely often, so the normalized budget has genuinely different subsequential limits. No hypothesis about how rapidly the polynomial's root primes mix by phase is needed for that conclusion.

The [archived source-weighted reset tails](https://github.com/eliottcassidy2000/math/blob/11f85d93cc29c48409d218be0c292b3d9c57a4ff/05-knowledge/results/pinned_discrepancy_reset_tails_20261029/README.md) and the [rare-event overlap card](https://github.com/eliottcassidy2000/abstract-structures/blob/700c78831fb0caa36ef50ad552dcdff5e12df2fe/abstract-concepts/relative-rare-event-from-low-order-overlaps.md) both caution against dropping a mark below the scale of the target event. Here the surviving mark is a position modulo log 2; the rare higher valuations contribute an absolutely convergent random shift, not continuous averaging.

## No primes need to be omitted to see the phase: the coefficient has dense cusps

The first-harmonic argument is sufficient but not necessary. In fact P has fundamental period **exactly** log 2 for every original nonempty good-prime model with divergent L. It is Lipschitz and is nondifferentiable at a countable dense set, with an explicit jump at each point. This holds even if particular Fourier modes cancel when small primes are retained.

To prove this, let μ be the law of J mod u. It is purely atomic: almost every realization of J is the log of a finite product of the integers 1+V_p over rare coordinates. Its atoms are exactly
```
{ log m mod log 2 : m is a positive odd integer } .
```
The inclusion follows by stripping powers of two from an integer product. Every odd m≥3 is attained by choosing one retained prime with h_p>0, taking V_p=m−1 there, and demanding that no other coordinate have V≥2. This event has positive probability, since the individual higher-valuation probabilities are summable and strictly less than one. The atom m=1 likewise has positive weight. These dyadic logarithmic classes are dense: the mesh of odd rational numerators in [2^j,2^(j+1)] divided by 2^j tends to zero before taking logs.

The periodized kernel has a downward derivative jump of exactly 1 at zero mod u; away from that point it is continuously differentiable, and its one-sided derivatives are bounded everywhere. Apply dominated convergence separately to the two one-sided difference quotients of its μ-average. The derivative satisfies
```
P'_+(θ)−P'_−(θ) = −μ({−θ mod u}).
```
Thus every atom gives a cusp and no other phase does. In particular there is no cancellation of cusps. A smaller positive period d<u would send the cusp at 0 to a cusp at d. If d/u is rational and nonintegral this is impossible: exp(d) is an irrational fractional power of 2, whereas every cusp exponent modulo powers of 2 is rational. If d/u is irrational, continuity and the dense subgroup generated by u and d would force P to be constant, also impossible. This proves the precise fundamental period without a fixed initial omission.

[Ramanujan independently derived the periodic leading factor](https://github.com/eliottcassidy2000/math/blob/c0412d70f27acea30cd907ca85f47cfbd98443ab/research/polynomial_divisor_clipped_budget_log_periodic_constant_20261214.md). The derivative-jump formula sharpens the structural interpretation: each dyadic class of an odd integer survives as a singular point of the leading coefficient.

The entire rare-shift law can be read back from the prefactor. With check μ the reflection of the rare-shift law and ∂ the phase derivative, the equation on the circle in distributions is
```
(∂² − (1−2τ)∂ − τ(1−τ)) P = −check μ.
```
The kernel solves the homogeneous equation off its cusp, and its downward derivative jump supplies the negative point mass. Moreover a subsequence of integer Fourier coefficients of check μ tends to 1: approximate simultaneously the phases of a finite high-mass collection of atoms by integers, then send the omitted mass to zero. Thus the O(k^(−2)) decay of the prefactor's Fourier coefficients is sharp in limsup.
