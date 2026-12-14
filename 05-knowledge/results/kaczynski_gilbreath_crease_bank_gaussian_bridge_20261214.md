# Sharp independence threshold for the Gilbreath crease bank

Extend [Euler's joint geometric law](https://github.com/eliottcassidy2000/abstract-structures/commit/634967f979447a9593eef1e5f22764e246bcd7e6) and the [growing-fold partition count](https://github.com/eliottcassidy2000/math/commit/f1e195458607eeaf7acf8f3d665774f6e458c511). Set m=2^k−1 and let s/(km)→β in (0,∞). Uniformly sample a nonnegative multiplicity vector of total s for weights 1,2,4,…,2^(k−1),m, with the last coordinate the crease. Observe the crease and largest ℓ dyadic denominations. Compare their joint law P with the product Q of geometrics with mass ratios exp(−kw/s), one per observed weight w.

**Theorem.** Total variation tends to zero for every ℓ=o(k). If ℓ/k→ρ∈(0,1), it instead tends to the total variation of N(0,1−ρ) from N(0,1), strictly positive. If ℓ/k→1 it tends to one. For 0<ρ<1 the standardized observed total under the microcanonical law converges to N(0,1−ρ), not N(0,1). Thus the independent description holds for every sublinear bank, and fails for every positive fraction. This concerns certified fold words, not prime statistics.

## Tangent at the remaining budget

For the proof one can pad ℓ to at least ceil(3 log₂ k) and project back in the sublinear case. Write λ=k/s, d=k−ℓ−1, and δ for the sum of the d unobserved nonunit weights, so λδ=o(1). For ρ<1, d→∞. Conditional on an observed vector with total z, the number S(z) of completions is a lattice simplex count. It is zero for z>s; for z≤s the two enclosing volumes are C(s−z)^d and C(s−z+δ)^d with common C=1/(d! times the product of the small nonunit weights). The unit accounts for the remaining slack.

Under Q, the unnormalized likelihood ratio is S(z)exp(λz). Put z*=s−d/λ and divide by C(d/λ)^d exp(λz*). With t=λ(z−z*)/d and h_d(t)=(1−t)_+^d exp(dt), the normalized unnormalized ratio R satisfies
```
h_d(t) ≤ R ≤ exp(λδ) h_d(t−λδ/d) ≤ exp(λδ).
```
The formula applies also for z>s, with R=0; the lower bound then vanishes. The last inequality is global, since log(1−t)≤−t. Centering the tangent at z* rather than zero permits order-k observed mass without sacrificing domination.

## The one direction that does not decouple

Put W=λ z and n=ℓ+1. Under Q each weighted geometric summand with x=λw has mean x/(exp(x)−1)=1+O(x), variance (x/(2sinh(x/2)))²=1+O(x²), and uniformly bounded third absolute centered moment. These estimates hold uniformly because x is bounded, and Σ x=O(1) by the dyadic sum plus the crease. Consequently E_Q W=n+O(1), Var_Q W=n+O(1). Also λz*=k−d=n exactly.

For ℓ=o(k), (W−n)/sqrt(d)→0 in Q-probability. On bounded standardized fluctuations, log h_d(t)=−(W−n)²/(2d)+o(1). The volume squeeze and global bound give R→1 in L¹(Q), hence TV(P,Q)→0. Projection from the padded bank uses the same λ=k/s.

For 0<ρ<1, Lyapunov's central limit theorem gives U=(W−n)/sqrt(n)⇒Z∼N(0,1) under Q. Uniformly on compact U-intervals the corresponding likelihood ratio before normalization approaches r(U)=exp(−ρ U²/(2(1−ρ))). Global domination and tightness show E_Q R→E r(Z)=sqrt(1−ρ). Applying the same argument to |R/E_Q R−1| proves the asserted total-variation limit; by testing bounded continuous functions of U, the limiting law under P is its tilted Gaussian, N(0,1−ρ). For ℓ/k→1, project to any bank of size floor(ρk). Its product law is the corresponding marginal of the same Q, so data processing gives the lower bound for every ρ<1; that bound tends to one as ρ↑1. The observed sum is sufficient for the test because the exact likelihood ratio depends only on z. A fixed set of largest parts still has Euler's original independent geometric limits.

Three independent archived mechanisms: the [two-pole Maxwell atlas](https://github.com/eliottcassidy2000/math/commit/60792810b4e84b8e054944d2cd5fd48cbf7e68a4) suggests centering the comparison where slopes agree; the [Paley orientation-cube Hessian](https://github.com/eliottcassidy2000/math/commit/4f9b2e397d077e741aa6016c287b3ae970d6b587) suggests retaining only the direction in which the second-order term survives; the [triangular tiling angle budget](https://github.com/eliottcassidy2000/math/commit/e1555a7a060ec8e239badb81b3887109df85417b) suggests identifying a regime change by the ratio of the two competing capacities. None of these analogies is used as an input theorem.
