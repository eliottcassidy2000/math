# The third full-phase Ferrers tail has an atomless refinement law

After subtracting [Shannon's exact linear and quadratic endpoint terms](https://github.com/eliottcassidy2000/math/blob/cdf675ed6b4e42c0edb8f62ba6b3a6834d959cae/research/shannon-ferrers-full-phase-quadratic-endpoint-tail.md), there remains a genuinely cubic clipping term. Its size is δ^(1+3β), with β=log_3 8 and δ=(3/8)^n. Its normalized values have an explicit, nondegenerate **atomless empirical distribution** along refinement depth. This is the synthetic Ferrers model.

Put σ=3^(−n), η=δ^β, L(v)=1+2σv. Denote the phase endpoints by b=l=1/3 and b=r=1, with signs − and +. Write c_l=7/72, c_r=7/9, q_b=c_b/4. Set θ_n=3^{k_n}δ in (1/3,1], with integer k_n. Use P, T₁, T₂ for the exact constant, linear and quadratic terms in Shannon's coordinate system (T₂ is the displayed term, not the expression plus its O remainder). Define E_n=I−P−T₁−T₂. Its empirical law is the pushforward of the log-uniform measure dθ/(θ log 3) on (1/3,1] by
```
G(θ) = [Q(7θ/12)^3 − Q(7θ/96)^3] / (64 θ^(3β)).
```
More precisely E_n/(δη³) tends to G(θ) along any subsequence with θ_n→θ where Q is continuous at both displayed arguments. This is not a claim of a uniform pointwise approximation at the moving ternary jumps.

## Cubic shoulder calculation

Let λ_b=3δ L(b), x_b=λ_b q_b, and α(z)=1+6σδz. After the constant and linear terms, the b-end contribution is exactly the integral of
```
4 L(b+x) α(z)^(-2) [Q(x)/8 − (z−q_b)/2]_+,
z≥q_b, 0≤x≤λ_b z.
```
For x≤x_b, the full positive triangle in z is present. Freezing its smooth multiplier at z=q_b produces T₂, and changes the contribution by O(σδ²η³): the rectangle's x-width is O(δ), its integral in z is O(η²), and the multiplier's variation in z is O(σδη). This is negligible at the cubic scale.

For the remaining shoulder set z=q_b+η S and x=x_b+λ_b η Y. Its domain is 0≤Y≤S and S is bounded uniformly by the quantile power bound. For θ_n→θ at a continuity point, self-similarity gives, uniformly on this bounded shoulder,
```
Q(x)/η → ζ_b = Q(3 q_b θ)/θ^β.
```
The smooth weights tend to one. The normalized shoulder integral is therefore
```
12 ∫_(0≤Y≤S) [ζ_b/8−S/2]_+ dY dS
 = 12∫_0^(ζ_b/4) S(ζ_b/8−S/2)dS
 = ζ_b³/64.
```
Subtract the left contribution. This is the third scale created by clipping the quadratic overshoot at the moving boundary; ignoring the shoulder entirely would drop it.

## Empirical law and lack of atoms

Since log_3(3/8) is irrational, the phases θ_n equidistribute logarithmically. The shoulder is bounded at the normalized scale. The subsequence statement and equidistribution imply convergence on bounded continuous observables: exclude short neighborhoods of finitely many large quantile jumps and use the uniform smallness of the remaining jump variation (Q is a pure-jump monotone quantile). Then shrink the exclusions, or equivalently restrict to compact subsets of continuity with arbitrarily high phase measure. Thus the displayed function describes the empirical law without assuming that individual jump layers are disjoint.

The difference of cubes in its numerator is positive, since Q is strictly increasing; its derivative is zero almost everywhere, since the two quantiles have pure-jump variation. Thus G'(θ)=−3β G(θ)/θ<0 at almost every θ. A level set of positive measure would have a density point where that derivative exists and is nonzero, impossible by taking a sequence of other points in the same level set. The limit therefore has no atoms, and in particular cannot reduce to one coefficient.

Archive connections: [the prior full-phase fractional wrap](https://github.com/eliottcassidy2000/math/blob/0579c917aa17a76e9371639bef4c8426b3652e09/research/weil-ferrers-full-phase-wrap-fractional-order.md) requires subtracting the *exact* known slope terms at this precision; [the balanced-zero empirical law](https://github.com/eliottcassidy2000/math/blob/249378c742379e21b5123e1a95feedb53e2dd466/research/hadamard-ferrers-balanced-zero-empirical-phase-law.md) uses the same log-depth rotation for a different local quantity; [the curvature decomposition](https://github.com/eliottcassidy2000/math/blob/2e570f3620f25f0bd79b32475529e40a6dc324bb/research/erdos-ferrers-quantile-exact-gap-superposition-and-corners.md) separates jump geometry from ordinary curvature. Here the measure on *refinement values* is atomless even though the quantile variation is atomic. None of these identities estimates the integer Gilbreath wall.
