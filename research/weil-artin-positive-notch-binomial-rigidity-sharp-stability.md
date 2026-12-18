# Sharp stability at a positive multiple notch

Rescale a named frequency to 1. Let μ be a probability measure on [0,mπ+ε] with ∫t^j exp(it)dμ=0 for j=0,…,m−1. The [continuum span bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b31cd2e54a7814ea61f7b1dcd99baa78d89357c6/sources/split-witt-artin-exact-grid-root-budget.md) says ε≥0. The [double-notch grid threshold](https://github.com/eliottcassidy2000/math/blob/069631a612259c027740a07619d97d8b08be3e5c/research/hardy-artin-positive-grid-double-notch-exact-span.md) shows that rounding this bound can lose a tick. Here is the all-multiplicity geometry near exact equality.

**Theorem.** At ε=0 the only clock is the fair binomial law on {0,π,…,mπ}, with weights w_k=2^(−m) binom(m,k). For fixed m and small ε≥0, the Wasserstein-1 distance to that law is O_m(√ε). For every m≥2 the exponent 1/2 is sharp. Consequently on a grid of phase θ with mπ/θ an integer, the nominal continuum horizon is attainable iff π/θ is itself an integer; at small positive excess the square of each node's distance to the grid is O_m(ε).

## Stability and exact equality

Use
```
G(t)=(-1)^(m-1) sin(t) ∏_{k=1}^{m-1}(t−kπ).
```
This is positive between consecutive nodes in [0,mπ], with double zeros at the interior nodes and simple zeros at the two endpoints. Its integral vanishes because it is a real linear combination of the notch moments. If d(t) is distance to the node set, compactness gives G(t)≥c_m d(t)^2 on [0,mπ]. On the extra interval G(t)≥−C_m ε and d(t)≤ε. Thus ∫d² dμ≤C'_m ε. The projection ν to nearest nodes satisfies W₁(μ,ν)≤(∫d² dμ)^(1/2). Each of the finite moment functions is Lipschitz on the full interval, so ν satisfies the signed scalar moment constraints Σ_k (−1)^k (kπ)^j ν_k=O_m(√ε), j<m, together with exact total mass 1.

The moment matrix of these m rows has rank m, by Vandermonde. Its nullspace is spanned by the binomial weights, by the vanishing mth forward differences of polynomials of degree less than m. Adding the total mass row makes it invertible. Therefore ν_k=w_k+O_m(√ε), which proves the asserted Wasserstein estimate and the unique equality case. For grid clocks, for small ε at least w_k/2 mass projects to each kπ. Its distance is pointwise at least dist(kπ,θℤ), proving the quantitative grid test. At zero excess, the mandatory node π gives the exact commensurability criterion. For example θ=2π/5, m=2 cannot attain five ticks, independently of the planar convex hull calculation.

## Sharpness: split one interior atom

Fix one interior index j. Start with m+1 atom weights and positions, keep position 0 fixed and split atom j into two with half its weight at x_j±r. Impose mass 1 and the m complex notch moments. The m+1 weights and the m positions x₁,…,x_m give 2m+1 real unknowns.

At r=0 the derivative is invertible. Its imaginary moment rows involve only position changes with entries w_k(−1)^k(kπ)^l, k=1,…,m and l=0,…,m−1. This is a diagonally rescaled square Vandermonde, so a kernel vector has zero position changes. The real moments and mass row then force all weight changes to vanish by the preceding argument. The implicit function theorem produces a unique nearby solution with all weights positive. Reflection r↦−r leaves the same equations, hence shifts all fitted parameters by O_m(r²). The two split atoms retain total weight bounded below and lie a distance r+O_m(r²) from the nearest old node. Thus W₁ to the binomial law is bounded below by a positive multiple of |r|.

For the exact overhead, insert the deformed clock into ∫G dμ=0. At every unsplit interior atom G=O_m(r⁴); the fixed first atom contributes zero. At the split atom the leading term is (w_j/2)G''(jπ)r²; at the last atom it is w_m G'(mπ)(x_m−mπ). Smoothness yields
```
x_m−mπ = [−w_j G''(jπ)/(2 w_m G'(mπ))] r² + O_m(r⁴).
```
The bracket is positive, since G''(jπ)>0 and G'(mπ)<0. The family therefore has excess comparable to r² and attains the square-root scale. It is a continuous construction, not a claim that any given discrete mesh realizes the perturbation.

## Archive links and scope

- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): a named multiplicity retains derivatives rather than only a band.
- [Fair-corner midpoint defect](https://github.com/eliottcassidy2000/abstract-structures/blob/e87db9e04a0936c43f1be9cccb142c7ad44269b5/abstract-concepts/fair-corner-clock-three-level-midpoint-defect.md): here reflection fixes a prescribed step lattice only when the physical clock's half-turn is commensurate.
- [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): the full marked derivative bank has two Vandermonde blocks, with positions recovered from the imaginary block before the real block solves for masses.

This is a local positive-clock stability theorem and does not locate the underlying frequencies.
