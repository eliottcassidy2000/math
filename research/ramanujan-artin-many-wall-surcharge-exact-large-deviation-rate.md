# Artin wall rounding: projection preserves both exponential tail rates

The [finite-dimensional corner law](https://github.com/eliottcassidy2000/math/blob/06064a509509fcb0430da39e93697aef81d121ce/research/artin-wall-rounding-voronoi-corner-upper-tail.md) describes the extreme tail as the tolerance shrinks with m fixed. Here m, the number of strips, tends to infinity. On comparable strip masses the projected-cube law has **exactly the same speed-m large-deviation rate as the independent-square model**, for lower as well as upper tails. The projection is not independent of the squares; its insignificance for lower-tail exponents needs a separate argument.

Normalize total strip mass to one, and set r_i=mL_i. Assume the r_i lie in a fixed compact interval [a,b]⊂(0,∞), and their empirical law converges to ν. Write Z_m=Q/m² for the normalized surcharge from the [projected-cube sampler](https://github.com/eliottcassidy2000/math/blob/73421844d5a66c7618f14c7ab0bac76efe3e6cf4/research/artin-mandatory-wall-voronoi-projected-cube-mean.md). Define

```
Λ(θ)=∫ log[∫_(−1/2)^(1/2) exp(θ u²/r) du] dν(r),
I(x)=sup_θ(θx−Λ(θ)).
```

For x between 0 and μ=∫(12r)⁻¹dν, the limit of m⁻¹ log Pr(Z_m≤x) is −I(x); for x between μ and x_max=∫(4r)⁻¹dν, the upper-tail analogue holds. This is the sampler's law. Identifying it with a bin-count orbit still requires per-dimension equidistribution, taken before the many-wall limit.

## Exact pressure and tilted proof

Replace the one fixed facet coordinate by an independent uniform V_i, in the coupling used for the [variance and Gaussian criterion](https://github.com/eliottcassidy2000/math/blob/420f292e35608c67af421c1bcb4b77702e95f441/research/ramanujan-artin-wall-surcharge-exact-variance-and-gaussian-criterion.md). Here the normalized change is deterministically O(1/m), since all r_i≥a. We may work with
`Z=Y−bar(V)²,` where `Y=m⁻¹ΣV_i²/r_i`. The pressure for Y is Λ by independence and weak convergence on [a,b].

For θ≥0 the upper comparison is immediate from Z≤Y. Under the normalized product tilt proportional to exp(θ mY), every V_i still has mean zero by sign symmetry, and E_θ(m bar(V)²)≤1/4. Jensen then gives E_θ exp(−θ m bar(V)²)≥exp(−θ/4), so the pressure is unchanged.

For θ<0, the opposite pressure inequality is no longer immediate from the size of the unweighted correction. Use the exact identity
`Z = min_t m⁻¹ Σ (V_i−r_i t)²/r_i`.
The minimum occurs at t=bar(V), since the r_i have mean one. It lies in [−1/2,1/2]. Discretize that interval at spacing 1/m. The logarithm of the number of grid points is O(log m), and the uniform error in m times the cost from replacing the minimum by a grid point is O(1) (indeed the objective is quadratic in t). For each t the integral of exp(θ(u−r_i t)²/r_i) over [−1/2,1/2] is maximized at t=0: the integrand is even and decreasing away from its center, so translating a length-one interval cannot increase its mass. Summing the grid bounds shows E exp(θmZ)≤exp(O(log m))E exp(θmY). The reverse bound follows from Z≤Y. This proves the same pressure on both sides without assuming independence after projection.

Chernoff gives the rate upper bound at each tail threshold. For the lower bound tilt the independent coordinates at the unique θ with Λ′(θ) a little inside the desired tail; the derivative is strictly increasing and ranges over (0,x_max). Under that tilt, Y converges in probability to Λ′(θ) and bar(V)→0 by bounded variance and sign symmetry. The change of measure on a shrinking fixed-width neighborhood of the tilted mean gives −I at that mean. Let it approach the specified threshold. The deterministic facet correction does not alter this argument.

## Relation to the corner regime

For each fixed compact family of r, as θ→+∞ the one-factor integral is asymptotic to (2r/θ) exp(θ/(4r)); the two endpoints supply the factor two. Therefore
`I(x_max−ε)=log(1/ε)−1−∫log(2r)dν(r)+o(1)`
as ε→0. For θ→−∞ the factor is asymptotic to sqrt(π r/|θ|), giving
`I(ε)=(1/2)log(1/ε)−(1/2)(1+log(2π)+∫log r dν(r))+o(1)`.
These follow by optimizing the endpoint asymptotics of Λ; the estimates are uniform in r∈[a,b] and can also be differentiated under the normalized one-factor tilt. The upper logarithmic slope agrees with the degree m−1 in the fixed-dimensional corner formula after division by m. The lower slope agrees with the small-ball dimension m−1 for a squared distance. This comparison does not interchange the two limits or assert their finite prefactors agree.

The proof retains the single common shift before taking an extremum, as in the [common suffix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md). These rates do not alter the uniform-bin arithmetic.
