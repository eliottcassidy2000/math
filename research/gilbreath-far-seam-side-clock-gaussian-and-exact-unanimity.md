# Far-seam side counts: exact unanimity and a logarithmic Gaussian law

Take the radius limit **first** in the [universal signed far-seam law](https://github.com/eliottcassidy2000/math/blob/61b9f95518798471009fc979be35c79bfc6b1d0e/research/hadamard-staircase-far-seam-universal-signed-shape.md). For k escaping sites the limiting density is proportional to `prod u_i² prod_(i<j)(u_i−u_j)²` on [−1,1]^k. Let N_+ count positive inverse positions, and c_j=4^(−j) binom(2j,j). The [same-side Cauchy product](https://github.com/eliottcassidy2000/math/blob/e59425553d0fa49143fe6895ff487ca79e1664d6/research/gauss-staircase-far-side-cauchy-product.md) simplifies to
```
Pr(N_+=0 or k) = 2^(1−k²−2k) / c_ceil(k/2)²      (k≥1).
```
This is asymptotic to `π ceil(k/2)·2^(1−k²−2k)`; at k=2 it is exactly 1/32. In contrast, the **typical** imbalance is only of order √log k, with
```
(N_+−k/2) / sqrt(log k/(2π²))  ⇒  standard normal.
```

## Exact Cauchy simplification

Let D_l(a)=det[(i+j+a)^(-1)]_(0≤i,j<l), with D_0=1. Integration of the squared Vandermonde gives the same-side ratio `2 D_k(3)/(D_ceil(k/2)(3/2) D_floor(k/2)(5/2))`: the positive-half moment matrix is shifted Hilbert, and the whole-interval moment matrix splits by even and odd indices. From the Cauchy determinant,
```
D_(l+1)(a)/D_l(a) = (l!)² Γ(a+l)² / [Γ(a+2l) Γ(a+2l+1)].
```
Using gamma duplication in the ratio for consecutive k gives for even k=2l a factor `2^(−4l−1)((l+1)/(2l+1))²`, and for odd k=2l+1 a factor `2^(−4l−5)`. Starting at k=1, these are precisely the ratios of the closed expression above, since c_(l+1)/c_l=(l+1/2)/(l+1). No independence of signs is used.

## Typical signs by a centered jump of the Hankel weight

For a real parameter s, the centered moment generating function is exactly the ratio of Hankel determinants for weights `u² exp[(s/2) sign u]` and `u²` on [−1,1]. This follows by multiplying the integrand by exp[s(N_+−k/2)]. Take root exponent α=2 at the sole interior singularity 0, no endpoint exponents, and pure imaginary jump parameter β=±is/(2π) (the choice of convention does not matter by reflection). In [Charlier–Gharakhloo, Theorem 1.3](https://arxiv.org/abs/1902.08162), the potential is V=0, with ψ=1/π in the arcsine density. The coefficient linear in k has no jump change because the singularity is at its median. The log k coefficient changes by −β². The constant changes by `−β² log 4 + log[G(2+β)G(2−β)/G(2)^2]`, where G denotes the Barnes G-function. These follow directly by substituting the parameters into the stated determinant asymptotic; there are no distinct singularities with a cross term. Consequently, for s in real compact sets,
```
E exp(s(N_+−k/2))
 = (4k)^(s²/(4π²)) · G(2+is/(2π))G(2−is/(2π))/G(2)^2
   · (1+O(log k/k)).
```
The theorem is uniform on a complex neighborhood of zero small enough that its jump parameters stay in the prescribed strip, so differentiating there also gives `Var(N_+)=log k/(2π²)+O(1)`. Taking s proportional to 1/√log k proves the Gaussian limit. The exact mean is k/2 by reflection. Unlike the unanimity probability this is a bounded-jump regime, and the two asymptotics cannot be interchanged.

The parity splitting of the moment matrix is a concrete [marked determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) calculation. The radius limit for each fixed k precedes the many-escape limits stated here; no growing-k uniformity in the original reciprocal bank is claimed. This is a geodesic coefficient law, not actual prime adjacency.
